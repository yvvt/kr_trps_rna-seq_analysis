"""@brief  Прогон ORA на наших DEG и на DEG iDEP при общем фоне и общей GMT;
           выдаёт метрики чувствительности выводов к расхождению списков.
"""
import os
import pandas as pd

from enrichment import parse_gmt, load_id_mapping, map_symbols, ora_by_direction, compare_ora

q="MY1-Fat_OM1"
GMT_PATH = r"D:\книги&статьи\биология\данные_секвинирования\idep_KEGG.gmt" # тот же файл, что загружен в iDEP
MAP_PATH = r"D:\книги&статьи\биология\данные_секвинирования\ensembl_to_gs.tsv"    # BioMart: Ensembl Gene ID + HGNC symbol
OURS_FULL = rf"D:\bmstu\5semestr\КР_ТРПС\out\{q}\results_{q}.csv"       # все протестированные гены -> фон
OURS_DEG = rf"D:\bmstu\5semestr\КР_ТРПС\out\{q}\deg_{q}.csv"        # наш список DEG (пороги уже применены)
IDEP_DEG = rf"D:\bmstu\5semestr\КР_ТРПС\data\{q}\idep_DEG_gene_list_{q}.csv"   # экспорт iDEP
FDR, FC, OUT = 0.1, 2.0, rf"D:\bmstu\5semestr\КР_ТРПС\out\{q}"


def main() -> None:
    full = pd.read_csv(OURS_FULL, sep=',', index_col=0)
    ours = pd.read_csv(OURS_DEG, sep=',', index_col=0)
    ours = ours[(ours['padj'] < FDR) & (ours['log2FC'].abs() >= FC)]  # страховка
    idep = pd.read_csv(IDEP_DEG, sep=',', dtype={'ensembl_ID': str},index_col=0)
    idep = idep[(idep['Adjusted_P_value'] < FDR) & (idep['log2FC'].abs() >= FC)]
##    print(len(list(full.index)),len(list(ours.index)),len(list(idep.index)),len(set(list(full.index)+list(ours.index))),len(set(list(full.index)+list(ours.index)+list(idep.index))))
    if (GMT_PATH).split('\\')[-1][:4]=='idep':
        mapping = {g: g for g in full.index}
    else:
        mapping = load_id_mapping(MAP_PATH)
    gene_sets = parse_gmt(GMT_PATH)

    # Фон: все протестированные гены нашего пайплайна, один и тот же для обоих прогонов.
    
    background = map_symbols(full.index, mapping)

    # Список 1: наш DEG.
    
    sig_ours = map_symbols(ours.index, mapping)

    # Список 2: DEG iDEP, преобразованный ТЕМ ЖЕ маппингом (не колонкой symbol!).

    sig_idep = map_symbols(idep.index, mapping)

    # Контроль 1: расхождение самих списков DEG.
    inter, union = sig_ours & sig_idep, sig_ours | sig_idep
    print(q)
    print(f'DEG: ours={len(sig_ours)}, idep={len(sig_idep)}, '
          f'common={len(inter)}, only_ours={len(sig_ours - sig_idep)}, '
          f'only_idep={len(sig_idep - sig_ours)}, Jaccard={len(inter)/len(union):.3f}')
    print('only_ours (пример):', sorted(sig_ours - sig_idep)[:10])
    print('only_idep (пример):', sorted(sig_idep - sig_ours)[:10])

    # Контроль 2: ORA на общем фоне и общей GMT, различаются только списки.
    print(len(background))
    print(len(gene_sets))
    ora_ours = ora_by_direction(ours, mapping,background, gene_sets)
    ora_idep = ora_by_direction(idep, mapping,background, gene_sets)
    ##cmp = compare_ora(ora_ours, ora_idep, q_thr=FDR)
    os.makedirs(OUT, exist_ok=True)
    for d in ('Up', 'Down'):
        a = ora_ours[ora_ours['direction'] == d].reset_index(drop=True)
        b = ora_idep[ora_idep['direction'] == d].reset_index(drop=True)
        cmp = compare_ora(a, b, q_thr=FDR)
        print(f'[{d}] Путей значимо: ours={cmp["n_sig_a"]}, idep={cmp["n_sig_b"]}, '
              f'Jaccard={cmp["jaccard_sig"]:.3f}, top20 overlap={cmp["top_overlap"]:.2f}, '
              f'Spearman p={cmp["spearman_p"]:.3f}')
        print(f'[{d}] Перевернувшиеся пути:', cmp['flipped'])
        cmp['merged'].to_csv(os.path.join(OUT, f'ora_compare_{d}.csv'), sep=';', index=False)
    ora_ours.to_csv(os.path.join(OUT, 'ora_ours.csv'), sep=';',index=False)
    ora_idep.to_csv(os.path.join(OUT, 'ora_idep.csv'), sep=';',index=False)
    cmp['merged'].to_csv(os.path.join(OUT, 'ora_compare.csv'), index=False)


if __name__ == '__main__':
    main()
