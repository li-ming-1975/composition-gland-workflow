import pandas as pd, os
OUT=r"D:\new-chat\paradol\bioinfo\Paper3"
x=pd.ExcelFile(os.path.join(OUT,"Supplementary_Table_S15_comparator_adjustment.xlsx"))
print(x.sheet_names)
for sh in x.sheet_names:
    df=pd.read_excel(x,sheet_name=sh,header=None)
    print("==",sh,df.shape)
    for i in range(min(len(df),25)):
        row=[str(v) for v in df.iloc[i].tolist() if str(v)!="nan"]
        if row: print(i,"|"," | ".join(row)[:260])
