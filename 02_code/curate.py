#!/usr/bin/env python3
"""Curate the raw discovery into a categorized, ranked inventory + markdown."""
import pandas as pd, re, csv

df = pd.read_csv("out/discovery_all.csv")
df["title"] = df["title"].fillna("")
df["organism"] = df["organism"].fillna("")

def categorize(r):
    t = (str(r.title) + " " + str(r.organism)).lower()
    src = r.source
    if src in ("MetaboLights", "MetabolomicsWB"):
        return "metabolome"
    if src == "NGDC-GSA":
        return "china_gsa"
    if src == "GEO":
        if re.search(r"coronary|atheroscler|carotid|myocard|heart failure|plaque|aort|vascular|stroke|cerebr", t):
            return "cardio_transcriptome"
        if re.search(r"kidney|renal|nephro|iga|glomerul|tubul|ckd|podocyt", t):
            return "kidney_transcriptome"
        return "other_transcriptome"
    if src == "SRA/ENA":
        return "gut_microbiome_cohort"
    return "other"

df["category"] = df.apply(categorize, axis=1)

# --- fix SRA: every SRA hit came from a (kidney disease x microbiome) query, so
# treat as relevant; merge enriched titles; filter host to human gut-associated ---
sra_raw = pd.read_csv("out/discovery_sra.csv")
sra_raw = sra_raw[sra_raw.n_downloadable > 0].copy()
enr_title = dict(zip(df[df.source=="SRA/ENA"].accession, df[df.source=="SRA/ENA"].title))
HOST_OK = re.compile(r"homo sapiens|human|human gut metagenome|human feces|human metagenome", re.I)
HOST_BAD = re.compile(r"mouse|mus musculus|rat|rattus|equine|soil|lung|oral|plant|bovine|pig|chicken", re.I)
sra_rows = []
for _, r in sra_raw.iterrows():
    org = str(r.organism)
    t = str(enr_title.get(r.accession, "") or r.title)
    is_human = bool(HOST_OK.search(org)) and not bool(HOST_BAD.search(org))
    q = str(r.get("query",""))
    tt = (t if t and t!="nan" else str(r.title))
    tt = f"{tt}  [q:{q}]"
    sra_rows.append({"source":"SRA/ENA","accession":r.accession,
        "title": tt[:120],"organism":org,
        "data_type":r.data_type,"n_runs":r.n_downloadable,"status":"Released/Public",
        "human":is_human,"relevant":True,"category":"gut_microbiome_cohort",
        "download":f"https://www.ebi.ac.uk/ena/browser/view/{r.accession}"})
sra_df = pd.DataFrame(sra_rows)
# drop the old SRA rows from df, append fixed
df = pd.concat([df[df.source!="SRA/ENA"], sra_df], ignore_index=True)
# relevance score: relevant + human + sample size
def score(r):
    s = 0
    if r.relevant: s += 2
    if r.human: s += 2
    try: s += min(float(r.n_runs)/50.0, 4)
    except: pass
    # boost disease specificity
    t = str(r.title).lower()
    if re.search(r"chronic kidney|ckd|esrd|end.stage|dialysis|uremi|iga nephropathy|hemodial", t): s += 3
    if re.search(r"gut|fecal|faecal|stool|microbiom|microbiota", t): s += 1
    return s
df["score"] = df.apply(score, axis=1)

cur = df[(df.relevant == True)].copy().sort_values(["category", "score"], ascending=[True, False])
cur.to_csv("out/inventory_curated.csv", index=False)

# ---- GWAS backbone (already downloaded, manually documented) ----
gwas = [
 ("Exposure","MiBioGen 211 taxa (gut microbiota mbQTL)","16,313 indiv / 24 cohorts","MR exposure","https://mibiogen.gcc.rug.nl/"),
 ("Outcome-Kidney","eGFR (CKDGen Wuttke2019, GCST008059)","N=567,460 EUR","MR outcome","FTP EBI GWAS"),
 ("Outcome-Kidney","CKD (CKDGen, GCST008064/65)","64,164 cases","MR outcome","FTP EBI GWAS"),
 ("Outcome-Kidney","IgA nephropathy (harmonised)","GWAS","MR outcome","local/OpenGWAS"),
 ("Outcome-Cardio","Coronary artery disease (CARDIoGRAMplusC4D, GCST003116)","~60k cases","MR outcome","FTP EBI GWAS"),
 ("Outcome-Cardio","Heart failure (HERMES Shah2020, GCST009541)","47,309 cases","MR outcome","FTP EBI GWAS"),
 ("Outcome-Cerebro","Stroke (GIGASTROKE Mishra2022, GCST90104539)","73,652 cases EUR","MR outcome","FTP EBI GWAS"),
]

def top(cat, n=10):
    return cur[cur.category == cat].head(n)

cats = [
 ("gut_microbiome_cohort", "肠道菌群队列 (16S/宏基因组) — 预测层(ML)+复制", "ESRD/CKD/透析粪便菌群，训练/验证风险预测模型"),
 ("metabolome", "代谢组 — 中介MR + 迈瑞标志物检测panel", "尿毒症毒素/粪便·血清代谢组，支撑中介与检测技术"),
 ("kidney_transcriptome", "肾脏转录组 — 多器官网络/ssGSEA(肾侧)", "IgAN/CKD bulk+单细胞，做通路活性与分子节点"),
 ("cardio_transcriptome", "心/血管/脑转录组 — 多器官网络(心脑侧)", "冠脉/动脉粥样/心衰转录组，连接并发症端"),
 ("china_gsa", "NGDC GSA(中国) — 待完善检索", "中国人群队列；GSA-Human为受控访问需DAC"),
]

lines = []
lines.append("# 公共数据集清单（实时 API 检索 · Released/可下载）")
lines.append("围绕「肠道菌群–代谢物–肠肾心脑多器官轴–ESRD并发症」，来源：NCBI SRA/ENA、GEO、MetaboLights、Metabolomics Workbench、NGDC GSA、GWAS Catalog。")
lines.append(f"\n原始命中 {len(df)} 条，相关 {int(df.relevant.sum())} 条。完整清单见 inventory_curated.csv。\n")

lines.append("## 0. 因果层 GWAS 主干（已下载到位）")
lines.append("| 角色 | 数据集 | 规模 | 用途 |")
lines.append("|---|---|---|---|")
for role, name, size, use, link in gwas:
    lines.append(f"| {role} | {name} | {size} | {use} |")

for cat, title, note in cats:
    if cat == "gut_microbiome_cohort":
        sub = cur[(cur.category == cat) & (cur.human == True)].head(14)
    else:
        sub = top(cat, 10)
    lines.append(f"\n## {title}")
    lines.append(f"*{note}*  （该类相关命中 {int((cur.category==cat).sum())} 条，下列为评分Top）\n")
    lines.append("| accession | 标题 | 物种 | 类型 | N | 链接 |")
    lines.append("|---|---|---|---|---|---|")
    for _, r in sub.iterrows():
        t = str(r.title).replace("|", "/")[:70]
        lines.append(f"| {r.accession} | {t} | {str(r.organism)[:18]} | {str(r.data_type)[:18]} | {r.n_runs} | [link]({r.download}) |")

lines.append("\n## 说明 / 待办")
lines.append("- **NGDC GSA**：站内检索为 JS 单页应用(SPA)，无服务端结构化结果接口可直接调用；可下载的多为模式动物数据。**真正相关的中国人群 CKD/菌群队列基本在 GSA-Human，属受控访问(Controlled)，须经 DAC 申请授权方可下载，API/爬虫无法绕过**。因此对「纯公共数据论文」其增量有限。若你已有某 CRA 授权或想申请，我可用 Playwright 渲染检索/或 iSeq(bioconda) 精确取号。")
lines.append("- 代谢物 GWAS（TMAO/硫酸吲哚酚/对甲酚硫酸盐/D-氨基酸）将单独从 GWAS Catalog/metabolomics-GWAS 定向获取，用于中介 MR。")
lines.append("- 菌群队列多为 16S（属/科层面）；宏基因组(WGS)队列（如 ESRD 队列）优先用于功能/通路与 ML。")

open("out/数据集清单.md", "w").write("\n".join(lines))
print("wrote out/inventory_curated.csv and out/数据集清单.md")
print("category counts:\n", cur.category.value_counts())
