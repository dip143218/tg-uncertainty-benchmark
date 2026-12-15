# Missing files and decisions (one consolidated request)

Everything below is marked in the manuscript where it matters. Sections that are fully supported by the existing files were drafted anyway; the items here do not block the draft but block submission.

## A. Missing information (only you can supply)

| # | What is missing | Why needed | Depends on |
|---|---|---|---|
| A1 | Author names, affiliations, corresponding author, funding, competing interests, ethics statement | Title page, journal form | Front matter |
| A2 | NumPy / SciPy / pandas versions of the RQ1 session (2026-12-12) and of the Flex20/Stiff20 analyses; the RQ1 machine and cores (only Python 3.13.18 is recorded; `environment.lock.json` lists no packages) | Reproducibility statement | Sections 3.2, 3.3, 3.8 |
| A3 | LAMMPS build identity for the Flex20/Stiff20 runs, MPI/OpenMP use per run, RAM (the log gives only "30 Mar 2026") | Methods 3.3 | Section 3.3 |
| A4 | Kaggle library versions (scikit-learn, XGBoost, NumPy) and hardware used for Notebooks 1 and 2 (not in the returned files) | Section 3.6 reproducibility | Sections 3.6, 3.7 |
| A5 | Public repository / archive, DOI, licence for data and code | Data and code availability | Final section |
| A6 | Confirmation of provenance of Table S8 and the pairing of the legends of Figures 2 and 3 with the image files (pairing was checked by eye in this session for both: legend panels match the images; the older "to confirm" note can be closed if you agree) | Figures 2, 3; Supplement | Section 4.2 |
| A7 | Tags of Section 4.3 (Stiff20 results) were aligned to the six labels in Phase 5 (change log MR-03); confirm or change | Label consistency | Section 4.3 |

## B. Literature that could not be read in full (legal routes only; your library access or author copies)

| Paper | DOI | Needed for |
|---|---|---|
| Carmona Esteva et al. 2024 | 10.1063/5.0207835 | Do not claim novelty of the window analysis; compare with their automatic range selection (5.3) |
| Buchholz et al. 2002 | 10.1063/1.1508366 | Direction and size of the rate shift in the closest bead-spring study (5.3) |
| Godey et al. 2018 (J. Comput. Chem.) | 10.1002/jcc.25069 | Mechanism background on fast cooling (5.3) |
| Greiner and Schwarzl 1984; Hieber 2022 | 10.1007/bf01329190; 10.1007/s00397-022-01344-1 | Experimental log-rate dependence (5.3) |

Also to complete from publisher records: full author lists, titles, volume and page numbers marked "[to complete]" in the reference list; published versions (if any) of the two Patrone tutorials (arXiv 1712.01900, 1801.02483); exact numbers attributed to Suter 2025, Shireen 2026, Lin 2021, Baker 2022, Everaers 2020 (read through a fetch tool's account).

**Important literature not covered (identified gap, not invented):** simulation studies of chain stiffness versus Tg in Kremer-Grest melts; machine-learning predictions of Tg and their uncertainty; further work on conformal prediction under distribution shift beyond the two arXiv preprints cited. A search for these was not part of this task.

## C. Decisions for you (defaults taken in the draft)

1. **Third model or further rates** to test the generality of the Flex20/Stiff20 pattern: not run; the draft states the limitation.
2. **Exploratory matched-calibration ML follow-up** (development data only; would need new frozen models): not done; mentioned in 5.6.
3. **Overlap-corrected variance of Option B subsets** (Patrone et al. 2016 style, exploratory, from the returned subset file): not computed; mentioned in 5.6.
4. **Figure count:** 11 main figures and 5 supplementary. Suggested at journal stage: move Figures 4, 6, 7 to the supplement. Default kept: all in the main text.
5. **Citation style:** author-year with DOI links in the markdown/docx. Convert to the target journal's numbered style when the journal is chosen.
