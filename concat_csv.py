import pandas as pd
import os
file1 = r"D:\bmstu\5semestr\КР_ТРПС\data\MY1-Fat_OM1\DEG_gene_list_MY1-Fat_OM1.csv"
file2 = file1[:-4]+' (1).csv'
file3= os.path.dirname(file1)+'\idep_'+os.path.basename(file1)
df1 = pd.read_csv(file1, sep=",")
df2 = pd.read_csv(file2, sep=",")
combined_df = pd.concat([df1, df2], ignore_index=True)
combined_df.to_csv(file3,index=False, sep=",")
