#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Сравнение двух таблиц GO-enrichment формата enrichment_gobp.csv.

Запуск:
    python compare_enrichment.py file_A.csv file_B.csv [-o out_dir] [--fdr-max 0.05]

Отчёты в out_dir:
    shared_pathways.csv   -- общие пути + статистика совпадения генов
    direction_changed.csv -- общие пути, сменившие направление (group)
    only_in_<A>.csv       -- пути, отсутствующие во втором файле
    only_in_<B>.csv       -- пути, отсутствующие в первом файле
    summary.txt           -- числовая сводка
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

EXPECTED = {"group", "FDR", "nGenes", "Pathway size",
            "Fold enriched", "Pathway", "URL", "Genes"}


def parse_genes(s: str) -> set:
    return {g.strip() for g in str(s).split(",") if g.strip()}


def fmt_int(x):
    return int(x) if pd.notna(x) else ""


def load(path: Path, fdr_max: float | None) -> pd.DataFrame:
    kw = dict(dtype=str, keep_default_na=False, encoding="utf-8-sig")
    df = pd.read_csv(path, **kw)
    if df.shape[1] < 3:                      # файл мог быть сохранён с ';'
        df = pd.read_csv(path, sep=";", **kw)
    if df.shape[1] < 3:
        sys.exit(f"{path}: не удалось определить разделитель")
    df.columns = [c.strip() for c in df.columns]
    miss = EXPECTED - set(df.columns)
    if miss:
        sys.exit(f"{path}: отсутствуют колонки {sorted(miss)}")

    out = pd.DataFrame({
        "group":   df["group"].str.strip(),
        "fdr":     pd.to_numeric(df["FDR"], errors="coerce"),
        "n_genes": pd.to_numeric(df["nGenes"], errors="coerce"),
        "pathway": df["Pathway"].str.strip(),
        "url":     df["URL"].str.strip(),
        "genes":   df["Genes"].map(parse_genes),
    })
    if fdr_max is not None:                  # единый порог для обоих файлов
        out = out[out["fdr"] <= fdr_max]

    out["go_id"] = out["url"].str.extract(r"(GO:\d+)", expand=False)
    out["key"] = out["go_id"].fillna(out["pathway"].str.lower())

    dup = out[out["key"].duplicated(keep=False)]
    if len(dup):
        print(f"WARNING {path}: дубли ключей {sorted(dup['key'].unique())}; "
              f"оставлена первая строка", file=sys.stderr)
        out = out.drop_duplicates("key", keep="first")
    bad = out[out["genes"].map(len) != out["n_genes"]]
    if len(bad):
        print(f"WARNING {path}: len(Genes) != nGenes для "
              f"{list(bad['pathway'])}", file=sys.stderr)
    return out.set_index("key")


def export_view(df: pd.DataFrame) -> pd.DataFrame:
    v = df.reset_index().copy()
    v["genes"] = v["genes"].map(lambda s: ", ".join(sorted(s)))
    return v[["key", "pathway", "group", "fdr", "n_genes", "url", "genes"]] \
        .rename(columns={"genes": "genes_list"})


def compare(a: pd.DataFrame, b: pd.DataFrame, na: str, nb: str, outdir: Path):
    shared  = [k for k in a.index if k in b.index]
    only_a  = [k for k in a.index if k not in b.index]
    only_b  = [k for k in b.index if k not in a.index]

    rows, all_inter = [], set()
    for k in shared:
        ra, rb = a.loc[k], b.loc[k]
        inter, union = ra["genes"] & rb["genes"], ra["genes"] | rb["genes"]
        all_inter |= inter
        rows.append({
            "key": k,
            "pathway": ra["pathway"],
            f"group_{na}": ra["group"],
            f"group_{nb}": rb["group"],
            "direction_changed": ra["group"] != rb["group"],
            f"fdr_{na}": ra["fdr"],  f"fdr_{nb}": rb["fdr"],
            f"nGenes_{na}": fmt_int(ra["n_genes"]),
            f"nGenes_{nb}": fmt_int(rb["n_genes"]),
            "n_shared_genes": len(inter),
            "jaccard": round(len(inter) / len(union), 4) if union else 0.0,
            "shared_genes": ", ".join(sorted(inter)),
            f"genes_only_{na}": ", ".join(sorted(ra["genes"] - rb["genes"])),
            f"genes_only_{nb}": ", ".join(sorted(rb["genes"] - ra["genes"])),
        })
    cols = ["key", "pathway", f"group_{na}", f"group_{nb}", "direction_changed",
            f"fdr_{na}", f"fdr_{nb}", f"nGenes_{na}", f"nGenes_{nb}",
            "n_shared_genes", "jaccard", "shared_genes",
            f"genes_only_{na}", f"genes_only_{nb}"]
    shared_df = pd.DataFrame(rows, columns=cols)
    changed = shared_df[shared_df["direction_changed"]]

    outdir.mkdir(parents=True, exist_ok=True)
    w = dict(sep=";", encoding="utf-8-sig", index=False)
    shared_df.to_csv(outdir / "shared_pathways.csv", **w)
    changed.to_csv(outdir / "direction_changed.csv", **w)
    export_view(a.loc[only_a]).to_csv(outdir / f"only_in_{na}.csv", **w)
    export_view(b.loc[only_b]).to_csv(outdir / f"only_in_{nb}.csv", **w)

    lines = [
        f"Файл A ({na}): путей={len(a)}, {dict(a['group'].value_counts())}",
        f"Файл B ({nb}): путей={len(b)}, {dict(b['group'].value_counts())}",
        f"Общих путей: {len(shared)}",
        f"Только в A: {len(only_a)}; только в B: {len(only_b)}",
        f"Сменили направление: {len(changed)}"
        + (": " + "; ".join(f"{r.pathway} ({r[f'group_{na}']} -> {r[f'group_{nb}']})"
                            for r in changed.itertuples()) if len(changed) else ""),
        f"Совпадений генов по общим путям (сумма): {sum(r['n_shared_genes'] for r in rows)}; "
        f"уникальных совпавших генов: {len(all_inter)}",
    ]
    if len(shared_df):
        top = shared_df.nlargest(5, "jaccard")
        lines.append("Топ-5 общих путей по доле совпавших генов (Jaccard):")
        lines += [f"  {r.pathway}: {r.n_shared_genes} совп., J={r.jaccard}"
                  for r in top.itertuples()]
    text = "\n".join(lines)
    (outdir / "summary.txt").write_text(text, encoding="utf-8")
    print(text)


def main():
    p = argparse.ArgumentParser(description="Сравнение двух enrichment-таблиц")
    p.add_argument("file_a"); p.add_argument("file_b")
    p.add_argument("-o", "--outdir", default="comparison_report")
    p.add_argument("--fdr-max", type=float, default=None,
                   help="применить единый порог FDR к обоим файлам")
    args = p.parse_args()
    a = load(Path(args.file_a), args.fdr_max)
    b = load(Path(args.file_b), args.fdr_max)
    compare(a, b, Path(args.file_a).stem, Path(args.file_b).stem,
            Path(args.outdir))


if __name__ == "__main__":
    main()
