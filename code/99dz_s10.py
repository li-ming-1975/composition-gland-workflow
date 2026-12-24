# -*- coding: utf-8 -*-
"""Build Supplementary Table S10: GEO search log and screening for a second lacrimal cohort."""
import os
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, PatternFill
from openpyxl.utils import get_column_letter

P = r"D:\new-chat\paradol\bioinfo\Paper3"
OUT = os.path.join(P, "Supplementary_Table_S10_geo_search.xlsx")

HDR = Font(bold=True, color="FFFFFF")
FILL = PatternFill("solid", fgColor="1F4E79")
WRAP = Alignment(wrap_text=True, vertical="top")

queries = [
    ("1", '(lacrimal gland[All Fields]) AND "Homo sapiens"[Organism] AND gse[Entry Type]', "GEO DataSets", 27),
    ("2", '(lacrimal[All Fields] AND (biopsy[All Fields] OR gland[All Fields])) AND "Homo sapiens"[Organism] AND gse[Entry Type]', "GEO DataSets", 27),
    ("3", '("dry eye"[All Fields] OR keratoconjunctivitis sicca[All Fields]) AND lacrimal[All Fields] AND "Homo sapiens"[Organism] AND gse[Entry Type]', "GEO DataSets", 7),
]

rows = [
 ("GSE105149", 49, "Array, HG-U133 Plus 2.0", "Gene expression in the human lacrimal gland",
  "Lacrimal gland", "7 normal, 27 non-specific orbital inflammation, 8 sarcoidosis, 3 GPA, 4 thyroid eye disease",
  "Used, discovery", "The lacrimal contrast of this study."),
 ("GSE157678", 6, "RNA sequencing", "Domed and flat colonies of ocular surface epithelial stem cells",
  "Ocular surface epithelium, cultured", "No clinical groups", "Excluded",
  "Cultured stem cell colonies, not lacrimal tissue, and no case group."),
 ("GSE159358", 8, "RNA sequencing", "Transcriptional characterisation of healthy lacrimal gland",
  "Lacrimal gland", "Healthy only", "Excluded",
  "Healthy tissue only, so there is no contrast to adjust; it can serve as a healthy reference but not as a replication cohort."),
 ("GSE159359", 27, "RNA sequencing", "Human Eye Transcriptome Atlas, healthy and diseased eye tissue",
  "Several eye tissues, 8 lacrimal", "Healthy atlas", "Excluded",
  "The lacrimal samples in the atlas carry no disease annotation."),
 ("GSE164403", 8, "Single-cell RNA sequencing", "Single-cell sequencing of human lacrimal gland tissue and organoids",
  "Lacrimal gland", "Tissue and organoids, no disease contrast", "Used, reference matrix",
  "Source of the lacrimal signature matrix in section 3.10."),
 ("GSE174653", 3, "Single-cell RNA sequencing", "Human iPSC-derived lacrimal gland-like organoids",
  "Organoids", "No clinical groups", "Excluded", "Organoids derived from induced pluripotent stem cells, not patient tissue."),
 ("GSE214974", 30, "Single-cell RNA sequencing", "B cells in primary Sjogren's syndrome",
  "Sorted B cells", "Sorted populations", "Excluded", "Sorted B cells rather than bulk tissue, so no composition information."),
 ("GSE215149", 20, "RNA sequencing", "SPARC-treated human corneal epithelial cells",
  "Corneal epithelium, cultured", "Treatment only", "Excluded", "Wrong organ and a cell culture experiment."),
 ("GSE228685", 1, "Spatial transcriptomics", "Spatial transcriptomics of adenoid cystic carcinoma of the lacrimal gland",
  "Lacrimal gland tumour", "One section, no control", "Excluded", "One spatial section with no control arm."),
 ("GSE228914", 7, "RNA sequencing", "Adenoid cystic carcinoma of the lacrimal gland against normal lacrimal gland",
  "Lacrimal gland", "5 adenoid cystic carcinoma, 2 normal", "Excluded, closest candidate",
  "The only series that contrasts lacrimal with lacrimal, but the control arm holds 2 samples and the case arm is a carcinoma rather than inflammation; too small for a four-group adjusted test and not the disease under study."),
 ("GSE23117", 15, "Array", "Minor salivary gland of Sjogren's syndrome against control",
  "Labial salivary gland", "10 Sjogren's syndrome, 5 control", "Used, replication",
  "One of the three replication cohorts of section 3.8."),
 ("GSE239464", 16, "RNA sequencing", "Immortalised human lacrimal gland epithelial cells in 2D and 3D culture",
  "Lacrimal epithelium, cell line", "Culture formats", "Excluded", "Immortalised cell line in two culture formats."),
 ("GSE252058", 5, "Single-cell RNA sequencing", "Atlas of the lacrimal sac in primary acquired nasolacrimal duct obstruction",
  "Lacrimal sac", "5 samples", "Excluded", "Lacrimal sac rather than lacrimal gland, single-cell, no control arm."),
 ("GSE253568", 17, "RNA sequencing", "Regulatory T cells and Th1 cells in Sjogren's syndrome",
  "Sorted T cells", "Sorted populations", "Excluded", "Sorted T cell subsets, not bulk gland."),
 ("GSE279818", 1, "RNA sequencing", "Toll-like receptor 8 positive monocytes in Sjogren's disease",
  "Single sample", "One sample", "Excluded", "One sample."),
 ("GSE280811", 6, "RNA sequencing", "Autophagy in lacrimal gland-like organoids",
  "Organoids", "No clinical groups", "Excluded", "Organoids."),
 ("GSE28996", 22, "Array", "Xenograft models of adenoid cystic carcinoma",
  "Xenografts", "Tumour models", "Excluded", "Xenografts of adenoid cystic carcinoma."),
 ("GSE290267", 8, "Array", "PACAP and regeneration of corneal epithelial cells",
  "Corneal epithelium", "Treatment only", "Excluded", "Corneal epithelium."),
 ("GSE299929", 12, "RNA sequencing", "Pan-cyclin-dependent kinase inhibition in adenoid cystic carcinoma",
  "ACC cell lines", "Drug treatment", "Excluded", "Cell lines under drug treatment."),
 ("GSE329190", 62, "RNA sequencing", "Zanubrutinib monotherapy for IgG4-related head and neck disease",
  "Peripheral blood", "Trial, blood transcriptome", "Excluded", "The transcriptome in this trial is peripheral blood, not gland."),
 ("GSE34816", 40, "Copy number", "Copy number alterations of MYB and NFIB in adenoid cystic carcinoma",
  "Tumour", "Tumour profiling", "Excluded", "Copy number rather than expression, and tumour only."),
 ("GSE351741", 12, "RNA sequencing", "Quercetin protection of corneal epithelium",
  "Corneal epithelium", "Drug treatment", "Excluded", "Corneal epithelium under treatment."),
 ("GSE35278", 114, "Copy number", "Marginal zone and lymphoplasmacytic lymphomas",
  "Lymphoma", "Tumour profiling", "Excluded", "Genomic profiling of lymphomas."),
 ("GSE40568", 13, "Array", "Labial salivary glands in IgG4-related disease against Sjogren's syndrome",
  "Labial salivary gland", "8 Sjogren's syndrome, 5 IgG4-related disease", "Used, labial contrast",
  "The labial contrast of this study."),
 ("GSE58331", 175, "Array", "Gene expression in the human orbit",
  "Orbital tissues, mixed", "Heterogeneous", "Excluded",
  "Mixed orbital tissue without a lacrimal-specific disease annotation; the deposited metadata do not separate the lacrimal samples into disease groups."),
 ("GSE76094", 18, "Array", "MYB-NFIB knockdown and IGF1R inhibition in adenoid cystic carcinoma cells",
  "ACC cell lines", "Knockdown", "Excluded", "Cell lines under knockdown."),
 ("GSE76497", 36, "Array", "Orbital cavernous haemangioma against benign lymphoepithelial lesions of the lacrimal gland",
  "Lacrimal gland and orbit", "9 lacrimal benign lymphoepithelial lesions, 9 orbital cavernous haemangioma, each spotted twice",
  "Excluded, closest candidate",
  "Nine lacrimal IgG4-related lesions, but the comparison arm is a haemangioma of the orbit, so the contrast crosses both organ and disease; the 36 arrays are 18 patients with technical duplicates."),
 ("GSE80225", 12, "Array", "Aquaporin gene therapy in a mouse model of Sjogren's syndrome",
  "Mouse", "Animal model", "Excluded", "Mouse, not human."),
 ("GSE88804", 22, "Array", "Adenoid cystic carcinoma and normal salivary gland",
  "Salivary gland", "Tumour and normal", "Excluded", "Salivary tumours, neither lacrimal nor inflammatory."),
 ("GSE89827", 8, "Array", "Human lacrimal gland against other ectodermal tissues",
  "Lacrimal gland and other tissues", "8 samples across tissues", "Excluded",
  "Compares lacrimal with other ectodermal tissues; no disease group, and no series matrix is deposited to recover group labels."),
]

notes = [
 ("Purpose", "Record how the search for a second human lacrimal cohort with controls was done, what it returned, and why each series was set aside. The point of the table is that the absence of a second cohort is a documented finding rather than an omission."),
 ("Database and date", "NCBI GEO DataSets (db=gds), queried through the E-utilities esearch and esummary endpoints on 24 December 2026."),
 ("Search strings", "Three strings, listed in sheet A. Each was restricted to Homo sapiens and to series entries. Hits per string were 27, 27 and 7; after removing duplicates, 30 series."),
 ("Criteria for a usable second cohort", "(i) bulk transcriptome of human lacrimal gland; (ii) within one series, a disease group against normal lacrimal, or two disease groups of the same organ; (iii) at least ten samples per arm, the minimum at which the adjusted test keeps a residue on 49-gene score sets; (iv) an expression matrix or raw files that can be recovered."),
 ("What came closest", "GSE228914 meets (i) and (iv) but fails (ii) and (iii): 5 adenoid cystic carcinomas against 2 normal lacrimal glands. GSE76497 meets (i) and (iii) but fails (ii): 9 lacrimal benign lymphoepithelial lesions against 9 orbital cavernous haemangiomas, with each patient spotted twice."),
 ("Consequence for the paper", "The lacrimal contrast has no replication cohort, and the limitation states this. Replication was done where a second cohort with controls does exist, in three minor salivary gland series (GSE23117, GSE127952, GSE154926). GSE127952 and GSE154926 came from a salivary search and are not part of this log."),
 ("What the table does not cover", "Conjunctival tissue. That contrast rests on a single nCounter series and no search for a second conjunctival cohort is recorded here."),
]

prov = [
 ("File", "Supplementary_Table_S10_geo_search.xlsx"),
 ("Sheet A", "Search log: string, database, hits per string."),
 ("Sheet B", "Screening of all 30 series returned, one row per series."),
 ("Sheet C", "Criteria, closest candidates, consequence."),
 ("Sheet D", "This sheet."),
 ("Script", "99dn_geo_lacrimal.py in the analysis directory; it issues the three esearch calls, then one esummary call over the merged identifier list and prints accession, sample count, type and title."),
 ("Re-run", "python 99dn_geo_lacrimal.py, with network access to eutils.ncbi.nlm.nih.gov. The screening decisions in sheet B were made by reading each series title, sample composition and, for the two candidates, the series matrix header."),
 ("Retrieval date", "24 December 2026. Counts may change as GEO is updated; the screening decisions were made on the series as they stood on that date."),
 ("Related", "The four contrasts of the study are GSE105149 (lacrimal), GSE40611 (parotid), GSE40568 (labial) and GSE311496 (conjunctival). The three replication cohorts are GSE23117, GSE127952 and GSE154926."),
]

wb = Workbook()
ws = wb.active
ws.title = "A_search_log"
ws.append(["String", "Query as submitted", "Database", "Restriction", "Date run", "Hits"])
for n, q, db, h in queries:
    ws.append([n, q, db, "Homo sapiens, series entries only", "2026-12-24", h])
ws.append(["", "Unique series after removing duplicates", "GEO DataSets", "", "2026-12-24", 30])

ws2 = wb.create_sheet("B_screening")
ws2.append(["Accession", "Samples", "Platform and type", "Title as deposited", "Organ", "Groups",
            "Decision", "Reason"])
for r in rows:
    ws2.append(list(r))

ws3 = wb.create_sheet("C_notes")
ws3.append(["Item", "Text"])
for a, b in notes:
    ws3.append([a, b])

ws4 = wb.create_sheet("D_provenance")
ws4.append(["Item", "Text"])
for a, b in prov:
    ws4.append([a, b])

widths = {"A_search_log": [8, 90, 16, 26, 12, 8],
          "B_screening": [12, 8, 26, 52, 26, 44, 22, 70],
          "C_notes": [30, 110],
          "D_provenance": [16, 110]}
for sheet in wb.worksheets:
    for i, w in enumerate(widths[sheet.title], start=1):
        sheet.column_dimensions[get_column_letter(i)].width = w
    for c in sheet[1]:
        c.font = HDR
        c.fill = FILL
        c.alignment = Alignment(wrap_text=True, vertical="center")
    for row in sheet.iter_rows(min_row=2):
        for c in row:
            c.alignment = WRAP
    sheet.freeze_panes = "A2"

wb.save(OUT)
print("saved", OUT, os.path.getsize(OUT), "rows", len(rows))
