# -*- coding: utf-8 -*-
from docx import Document
import pandas as pd
DST = r"D:\new-chat\paradol\bioinfo\Paper3\Manuscript_composition_workflow_v3_20261224.docx"
d = Document(DST)
txt = "\n".join(p.text for p in d.paragraphs)
for k in ["114 parotid", "115 ", "zenodo.25452929", "25324392", "size-matched random marker sets",
          "2.7 Null calibration", "3.3a The absolute", "one-covariate", "about 90% of their variance",
          "immune score only"]:
    print(k, "->", txt.count(k))
a = pd.read_csv(r"D:\new-chat\paradol\bioinfo\Paper3\permutation_null.csv")
b = pd.read_csv(r"D:\new-chat\paradol\bioinfo\Paper3\specificity_partial_r2.csv")
out = r"D:\new-chat\paradol\bioinfo\Paper3\Supplementary_Table_S14_null_calibration.xlsx"
with pd.ExcelWriter(out, engine="openpyxl") as w:
    a.to_excel(w, sheet_name="A_random_marker_null", index=False)
    b.to_excel(w, sheet_name="B_increment_over_PC1", index=False)
    pd.DataFrame({"note": [
      "A: observed median per-gene R2 of the five compartment scores vs the null from redrawing five marker sets of identical size from non-marker genes (500 draws, seed 20261224).",
      "B: median R2 with PC1 alone, with PC1 plus the five scores, and the increment; compared with the increment for size-matched random sets (200 draws).",
      "Conjunctival panel (GSE311496, 579 immune genes): only the immune score has >=3 of its 16 markers (10 present), so its R2 is a one-covariate value and the increment analysis is not applicable.",
      "Scripts: code/99_D_null_calibration.py, code/99b_D_null_partial.py; numbers here are the ones cited in v3 sections 2.7, 3.3a and the Limitations."]}).to_excel(w, sheet_name="C_readme", index=False)
print("saved", out)
