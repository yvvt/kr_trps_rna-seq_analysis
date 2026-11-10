"""@brief  Демонстрационный прогон этапов 1-2 на датасете GSE280361."""
import os

from data_loader import preprocess, infer_sample_groups
from analyzer import run_deg_analysis

COUNTS_PATH = r"data/GSE280361_counts_OCM_YCM_treated_WAT_MPS.xlsx"
SHEET = "gene_count"
TEST_GROUP, REF_GROUP = 'Fat_OM1-FY2'.split('-')
OUT_DIR = fr"D:\bmstu\5semestr\КР_ТРПС\out\{TEST_GROUP}-{REF_GROUP}"
FDR_CUTOFF, MIN_FC = 0.1, 2.0


os.makedirs(OUT_DIR, exist_ok=True)

# Этап 1
pp = preprocess(COUNTS_PATH, sheet=SHEET)
print(f"Генов до фильтра: {pp.n_genes_before}, после: {pp.n_genes_after}")  # КТ1: ожидаем 17216
pp.filtered.to_csv(os.path.join(OUT_DIR, "counts_filtered.csv"))
pp.logcpm.round(6).to_csv(os.path.join(OUT_DIR, "logcpm_edger.csv"))       # КТ2: сверка с iDEP "Processed data"

# Этап 2
groups = infer_sample_groups(pp.filtered.columns)
res = run_deg_analysis(pp.filtered, groups, TEST_GROUP, REF_GROUP, FDR_CUTOFF, MIN_FC)
tag = f"{TEST_GROUP}-{REF_GROUP}"
res.results.to_csv(os.path.join(OUT_DIR, f"results_{tag}.csv"))
res.deg.to_csv(os.path.join(OUT_DIR, f"deg_{tag}.csv"))
print(f"DEG {tag}: {len(res.deg)} (up {res.n_up}, down {res.n_down})")     # КТ4: сверка с вкладкой DEG1


