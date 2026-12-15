# District tables for the O-D matrix

Figures transcribed from public sources; see `docs/od_matrix_plan.md` for how each is used.
All accessed 2026-12-14.

- `inei_2017_commuting_district.csv` is an **input**: workers and students by home district
  (productions) and by district of work or study (attractions), and the share staying in
  their district (validation).
- `census_2025_district_population.template.csv`: copy to `census_2025_district_population.csv`
  and fill in the census 2025 populations to build the 2025 scenario (`od/v1_2025.env`).
- `pmus_2017_pt_am_peak_district.csv` is used **for validation only**: its "generated"
  figures are AM-peak origins, not residence-based productions (plan, section 2.3).

| File | Source | Year | Unit |
|---|---|---|---|
| `pmus_2017_pt_am_peak_district.csv` | PMUS Arequipa 2022-2042 (EGIS-Rupprecht, document of 2022-10-23), Figures 40 and 41, printed pages 54-55 (PDF pages 55-56). <https://www.mobiliseyourcity.net/sites/default/files/2024-04/2022-10-23_Documento_PMUS-AQP_VFinal%28Word97%29.pdf> | 2017 base-year model, AM peak 06:45-07:45 | public-transport trips per hour generated / attracted by district |
| `inei_2017_commuting_district.csv` | INEI & CELADE-CEPAL (2024), *Peru: Migracion interna y movilidad para estudiar y trabajar en cinco areas metropolitanas, 2007 y 2017*, Excel annex, sheets A73 (work) and A45-A47 (study). <https://cdn.www.gob.pe/uploads/document/file/6740536/5846499-anexos.xlsx> | Census 2017 | per district: commuting balance (persons), balance per 100 residents, % retained (work or study in the district of residence) |

The PMUS values were read off low-resolution maps. Four labels have a doubtful digit
(noted per row); the rounded figures in the text on printed page 53 agree with every
label it mentions, and the generated (97,845) and attracted (97,796) sums agree with each
other and with the 98,010 public-transport trips/h on printed page 51 to within 0.2%.

The INEI values are copied from the annex without rounding. The annex covers the 21
districts INEI counts as the city of Arequipa; Yarabamba and Quequena have no blocks in
the metro box.
