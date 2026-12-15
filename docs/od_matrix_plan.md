# O-D matrix for the coarse zones: data, method and plan

The optimizer (nsga-2-test) needs an origin-destination (O-D) demand matrix between the
125 coarse zones of [coarse_zoning.md](coarse_zoning.md). No real O-D matrix for Arequipa
is public. This document plans an **estimated** matrix: a doubly constrained gravity
(entropy-maximising) model on the coarse graph, calibrated to public figures.

**Status: v1 (2017 base).** `od_v1_central.json` is the matrix for the optimizer.
- Trip generation and attraction come from the census 2017 commuting tables (workers and students by home and by destination district), scaled to the PMUS total of 98,010 public-transport trips in the AM peak hour.
- Inside districts, attractions are spread by OSM points of interest (work) and by school enrolment from the MINEDU Censo Educativo 2025 padrón (study).
- β = 0.059429/min, calibrated to the PMUS mean trip time.
- The PMUS district maps are used only to validate (section 5).
- Section 6 covers:
  - the central matrix, the 44-member ensemble and the sensitivity variant for the missing centre origins;
  - where to get the school enrolment file, which v1 needs;
  - the 2025 scenario, ready but not built.

The optimizer's old placeholder (gravity with production = attraction = population, β =
ln 2 / median time) is superseded; draw no conclusions from it.

Every figure here gives its source, year and page. All web sources were accessed on
**2026-12-14**. "Printed p." is the page number printed on the page; the PDF page is given
when it differs.

Contents:
1. [Data inventory](#1-data-inventory)
2. [Figures extracted](#2-figures-extracted)
3. [Method](#3-method)
4. [Calibration results](#4-calibration-results)
5. [Validation (v1, 2017 base)](#5-validation-v1-2017-base)
6. [The v1 matrices (2017 base)](#6-the-v1-matrices-2017-base)
7. [Open questions and data to get manually](#7-open-questions-and-data-to-get-manually)
8. [Code](#8-code)
9. [References](#9-references)

## 1. Data inventory

Uses: **P** = trip production, **A** = trip attraction, **C** = calibration or validation target.

| Source | What it gives | Spatial unit | Year | How to get it | Licence | Effort | Use |
|---|---|---|---|---|---|---|---|
| **PMUS Arequipa 2022-2042** (EGIS-Rupprecht for MPA/IMPLA, document of 2022-10-23) | AM-peak trips by mode (163,540 trips/h; 98,010 by public transport, PT), mode split, **PT trips generated and attracted per district**, desire lines, mean trip time and length by mode, corridor loads, commercial speed | District (19 districts); the model has its own transport zones, not published | 2017 base-year model, adjusted with 2021 counts and O-D surveys | Direct PDF download: <https://www.mobiliseyourcity.net/sites/default/files/2024-04/2022-10-23_Documento_PMUS-AQP_VFinal%28Word97%29.pdf> (202 pages) | No licence stated; public EU-funded report, cite it | **Done** (section 2.1) | C (validation only, section 2.3) |
| PMUS technical support reports ("Informes Técnicos de Soporte", ITS) and the transport model itself (zoning, calibrated 2017 matrices, 2021 O-D survey database) | The real zonal O-D matrices behind the figures above | PMUS transport zones | 2017 / 2021 | Not public. The PMUS (printed p.10) says they are separate documents. The capacity4dev library pages that might hold them returned HTTP 403/429 to automated fetches (not retried). Ask IMPLA, MPA (Gerencia de Transporte Urbano / SITransporte) or MobiliseYourCity/AFD | Unknown | Request | C (best possible target) |
| **INEI-CEPAL (2024), *Migración interna y movilidad para estudiar y trabajar en cinco áreas metropolitanas, 2007 y 2017*** + Excel annex | Census 2017 commuting **for work** (employed aged 14+) **and study** (3-12, 13-18, 19+) per district: balance, balance per 100 residents, % retained. From these, residents and workplace/school totals per district (section 2.2) | District (21 districts of the city of Arequipa) | Census 2017 | Report: <https://www.inei.gob.pe/media/MenuRecursivo/publicaciones_digitales/Est/Lib1968/Libro.pdf> (129 MB). Annex: <https://cdn.www.gob.pe/uploads/document/file/6740536/5846499-anexos.xlsx> | Public INEI publication; no licence text checked, cite it | **Done** (section 2.2) | **P, A** (district level), C |
| INEI Census 2017 microdata / REDATAM | The full **district-to-district** commuting tables (work, study), not just their margins. The census captures only district of residence and of work/study (INEI-CEPAL 2024, p.5) | District | 2017 | REDATAM web: <https://censos2017.inei.gob.pe/redatam/> (responds; the user guide does not list the variables, so it is unverified whether the work/study district can be cross-tabulated online) | Public | Manual (a few hours) | C (strongest public target) |
| INEI Censos Nacionales 2025 | District population 2025 (INEI says Arequipa department ~1.815 million; press reports Cerro Colorado ~262 thousand) | District | 2025 | District results published July 2026 according to the press. The INEI news page on gob.pe returned **HTTP 418** to the fetch tool, so not retrieved: <https://www.gob.pe/institucion/inei/noticias/1420177-censos-nacionales-2025-poblacion-total-de-arequipa-alcanza-1-millon-815-mil-habitantes> | Public | Manual (minutes) | P (2025 update) |
| 2007 household O-D survey (ALG/TMB/INYPSA) and its updates (TARYET 2013; SNIP 77545 feasibility study, TransCAD model) | Household O-D survey of 4,100 households (also "4,000"), 184 zones, trip purposes, daily trips per person; an O-D matrix used in the BRT studies | 184 zones | Dec 2007 | Described in MPA, *Actualización del Plan Regulador de Rutas* (2015), printed p.3 and pp.10-11: <https://www.muniarequipa.gob.pe/descargas/transportes/plan_regulador_2015.pdf>. The survey itself is not public: request MPA / SITransporte | Unknown | Request | P (trip rates by purpose), C (old) |
| PDM 2025-2045 and PAT 2025-2045 (IMPLA) | Mobility diagnosis; possibly O-D or "zonas de transporte" annexes | Unknown | 2025-2026 | **Not found.** impla.gob.pe serves a bare directory index instead of a site. The press reports the final PDM was due July 2026 and IMPLA committed to publish it on 2026-11-06 (Congress note, not verified that it happened). No Google Drive folder was found by search | Unknown | Manual | Unknown |
| **MINEDU ESCALE, Padrón de instituciones educativas 2025** | Every school with **enrolment (`TALUM`)** and coordinates (`NLAT_IE`, `NLONG_IE`) (verified in the 2025 dictionary, `PADRON.DBF`) | Point | 2025 | Dictionary: <https://escale.minedu.gob.pe/documents/inicio/Bases%20de%20datos/A.%20Censo%20Educativo/2025/00_Diccionario%20marco%20censal%202025.pdf>. Data: `00_Padron.zip` in the same folder (11 MB, has `TALUM`). The weekly `Padron_web_*.zip` of the "Padrón de IIEE" page has **no** enrolment | Public; licence not stated | **Done**: downloaded 2026-12-15; **part of v1** (6.1) | A (education) |
| SUNEDU / universities | Higher-education enrolment by campus | Campus | recent | Not checked | - | Manual | A |
| RENIPRESS (SUSALUD) / MINSA REUNIS "Datos abiertos" | Health facilities with category; coordinates unconfirmed | Point or district | recent | Not verified: no download with coordinates found by search. Look in REUNIS "Datos Abiertos" and datosabiertos.gob.pe | Public | Manual | A (health) |
| INEI V Censo Nacional Económico 2022 (CENEC), Arequipa volume | Establishments, output, employed persons | **Province only** in the published volume (checked: all tables are by province or activity) | 2021-2022 | <https://www.inei.gob.pe/media/MenuRecursivo/publicaciones_digitales/Est/Lib1979/libro04.pdf>. District level needs INEI microdata or a request | Public | Request | A (jobs) |
| **OpenStreetMap POIs** (OSMnx / Overpass) | Schools, universities, health, markets, offices, shops, food, industrial and commercial land use | Point / polygon | Downloaded 2026-12-14 | `od/pois.py` downloads them to `data/osm_pois.json` | ODbL 1.0 (attribution: © OpenStreetMap contributors) | **Done** | A (proxies) |
| Comparable cities: Lima-Callao O-D survey (JICA 2012), INEI-CEPAL 2024 for Trujillo and Cusco | Trip generation models by purpose (Lima), retention patterns (Trujillo, Cusco) | Zone / district | 2012 / 2017 | JICA reports: <https://openjicareport.jica.go.jp/710/710/710_709_12087532.html>. Not extracted. A search snippet quotes 2.1 trips/person/day for a 2006-07 Lima feasibility study (**unverified**) | Public | Manual | Plausibility of rates and beta |
| UNSA thesis on corridors from the O-D matrix of the southern cone (Jacobo Hunter, JLByR, Socabaya, Characato) | A local O-D matrix (probably from the 2007 survey) | Zones | ~2010s | <https://alicia.concytec.gob.pe/vufind/Record/UNSA_c963a35cf81df198c3d0d304bde3d10c>; not opened | Thesis | Manual | C (local check) |

## 2. Figures extracted

### 2.1 PMUS Arequipa 2022-2042

Source: Plan de Movilidad Urbana Sostenible de Arequipa 2022-2042, EGIS-Rupprecht Consult
for the Municipalidad Provincial de Arequipa and IMPLA, document dated 2022-10-23, PDF
from mobiliseyourcity.net (link in section 1). According to the MobiliseYourCity 2026
factsheet, the SUMP was completed in Q1 2023 and adopted in Q1 2024.

**Demand model (printed pp.50-51, PDF 51-52).** A 4-step model that the consultants were
given (base year 2017) was extended to the whole metropolitan area, with 8 external
entries/exits. Its 2017 matrices were adjusted using counts and O-D surveys of
August-September 2021 at 5 common count points, then calibrated at the assignment stage.
The zoning is shown in Figure 34 but not tabulated. The O-D survey points are in Figure
35. Modelled modes: private car, taxi, freight, public transport.

**Global figures, AM peak hour 06:45-07:45, 2017 (printed p.51, PDF 52):**

| Mode | Trips/h |
|---|---:|
| Private vehicle | 37,900 |
| Taxi | 27,630 |
| Public transport | **98,010** |
| Total motorised passengers | 163,540 |
| Freight (printed p.52) | 4,110 |

- Motorised mode split: PT 60%, car 23%, taxi 17% (printed p.51; Table 29 indicators M-1 to M-3, printed p.81, PDF 82).
- Global mode split, motorised and not (printed p.10, PDF 11): walking 17%, bicycle 1%, regular PT 46%, school transport 2%, taxi 13%, car 18%, motorbike 1%, "auto colectivo" 3%.
- Projection (printed p.10): 163,500 trips/h in 2017; 179,000 in 2024 (+9.5%); 190,700 in 2032 (+16.7%); 201,300 in 2042 (+23.1%).
- PT commercial speed 7.3 km/h at the peak, 23.2 km/h off-peak (printed p.11 and the indicator table, printed p.39, PDF 40). The coarse graph's bus times are already calibrated to the 7.3 km/h ([street_network.md](street_network.md)).
- Supply: 119 routes, ~2,029 formal vehicles, about 1,291 informal vehicles, which are 39% of all PT vehicles (printed pp.11-12).
- Population: 1,030,492 in the 19 metropolitan districts (INEI 2017, printed p.30, PDF 31); province 1,080,635 (2017), IMPLA estimate 1,393,138 for 2025 (printed p.29, PDF 30).

**Mean trip by mode, 2017 (printed p.56, PDF 57; Table 29, printed p.81, PDF 82):**

| Indicator | Value |
|---|---|
| M-4/M-5 Private vehicle | 4.2 km, 14 min |
| M-6/M-7 Taxi | 2.8 km, 9 min |
| M-8 **PT mean distance** | **3.4 km** |
| M-9 **PT mean time (on board, waiting, stops)** | **38 min** |
| M-10 **PT mean time (on board and stops)** | **34 min** |
| M-11 PT total time stopped along the trip | 19 min |
| M-12 Mean fare | S/ 0.88 |

Note: 3.4 km in 34 min is 6.0 km/h, close to the 7.3 km/h commercial speed. At 7.3 km/h,
3.4 km takes 28 min.

**PT trips generated and attracted per district, AM peak, 2017 model (Figures 40 and 41,
printed pp.54-55, PDF 55-56).** These were transcribed from low-resolution maps into
`od/targets/pmus_2017_pt_am_peak_district.csv`. The PMUS text (printed p.53) rounds the
largest ones, and every rounded value agrees: Arequipa 20,600 out / 28,700 in; Cerro
Colorado 13,900; Alto Selva Alegre 10,100; Paucarpata 10,400; JLByR 11,000 out.

Four labels have a doubtful digit: Cayma generated, Tiabaya generated, and Yura generated
and attracted. Yura's first digit was read as 1, because then the generated sum (97,845)
and the attracted sum (97,796) agree with each other and with the 98,010 total to within
0.2%; a 3 would add 2,000 to one of them. Chiguata is not labelled on the maps, and
Quequeña has no blocks in the metro box. The table also shows each district's 2017
population in the coarse layer, and the INEI census commuting figures of section 2.2:

| District | UBIGEO | Coarse zones | Pop. 2017 (blocks in box) | PT generated /h | PT attracted /h | Generated per 1,000 residents | Workers living | Workers working | Work retention | Students living | Students studying |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Arequipa | 040101 | 6 | 55,167 | 20,585 | 28,702 | 373 | 28,560 | 108,089 | 69.9% | 17,755 | 95,389 |
| Alto Selva Alegre | 040102 | 8 | 85,757 | 10,073 | 3,615 | 117 | 38,402 | 18,592 | 37.9% | 28,602 | 15,183 |
| Cayma | 040103 | 9 | 91,187 | 5,545 | 4,650 | 61 | 41,978 | 31,927 | 44.8% | 30,684 | 21,120 |
| Cerro Colorado | 040104 | 25 | 196,909 | 13,945 | 14,251 | 71 | 85,487 | 75,773 | 58.4% | 64,991 | 42,616 |
| Characato | 040105 | 2 | 12,905 | 711 | 343 | 55 | 5,665 | 3,451 | 42.5% | 4,083 | 1,525 |
| Chiguata | 040106 | 1 | 1,394 | | | | 1,368 | 1,301 | 62.5% | 783 | 376 |
| Jacobo Hunter | 040107 | 6 | 49,454 | 4,061 | 3,557 | 82 | 21,461 | 15,321 | 42.8% | 16,072 | 12,163 |
| Mariano Melgar | 040109 | 8 | 62,051 | 6,781 | 3,891 | 109 | 28,381 | 18,215 | 43.0% | 18,811 | 13,370 |
| Miraflores | 040110 | 7 | 60,361 | 5,749 | 5,834 | 95 | 28,380 | 22,254 | 42.9% | 19,547 | 11,303 |
| Mollebaya | 040111 | 1 | 4,253 | 9 | 0 | 2 | 2,259 | 1,285 | 44.6% | 1,398 | 445 |
| Paucarpata | 040112 | 13 | 131,073 | 10,400 | 7,551 | 79 | 58,797 | 41,387 | 47.3% | 42,381 | 26,554 |
| Quequeña | 040115 | - | 0 | 0 | 1 | | 2,288 | 774 | 29.4% | 1,123 | 264 |
| Sabandía | 040116 | 1 | 4,368 | 221 | 187 | 51 | 1,924 | 1,376 | 38.8% | 1,360 | 742 |
| Sachaca | 040117 | 3 | 23,913 | 383 | 384 | 16 | 10,659 | 10,548 | 41.5% | 8,061 | 6,331 |
| Socabaya | 040122 | 10 | 75,145 | 4,328 | 3,307 | 58 | 33,903 | 21,043 | 43.1% | 24,466 | 14,397 |
| Tiabaya | 040123 | 2 | 16,065 | 776 | 516 | 48 | 6,856 | 7,253 | 55.5% | 5,066 | 4,327 |
| Uchumayo | 040124 | 3 | 13,773 | 44 | 66 | 3 | 6,072 | 11,351 | 55.3% | 4,542 | 2,497 |
| Yanahuara | 040126 | 3 | 25,247 | 1,914 | 2,068 | 76 | 11,855 | 21,350 | 38.3% | 7,862 | 24,481 |
| Yarabamba | 040127 | - | 0 | | | | 707 | 1,032 | 62.7% | 329 | 270 |
| Yura | 040128 | 5 | 31,794 | 1,356 | 1,099 | 43 | 15,132 | 9,886 | 46.5% | 10,002 | 6,788 |
| José Luis Bustamante y Rivero | 040129 | 12 | 81,476 | 10,964 | 17,774 | 135 | 36,811 | 44,736 | 43.0% | 26,433 | 34,210 |
| **Total** | | 125 | 1,022,292 | 97,845 | 97,796 | 96 | 466,945 | 466,945 | | 334,351 | 334,351 |

Two things stand out (section 2.3 checks the first against the census):
- **The PMUS "generated" figures are AM-peak origins, not trips produced by residents.**
  The district of Arequipa originates 373 PT trips/h per 1,000 residents, against 96 for
  the city. Many of its 7 a.m. origins are therefore not homes: transfers, trip chains,
  or people who start elsewhere than at home.
- Sachaca (16 per 1,000) and Uchumayo (3 per 1,000) are implausibly low next to similar
  peripheral districts (43-82). This is probably an artefact of the PMUS zoning or of
  which district its zones were mapped to. It is an open question (section 7).

**Desire lines (printed p.55, PDF 56).** The PT desire lines with the district of Arequipa
are above **2,500 trips/h per direction** for Cerro Colorado, Alto Selva Alegre,
Paucarpata and José Luis Bustamante y Rivero. Shorter flows also form an eastern
sub-sector: Arequipa, Miraflores, Mariano Melgar, Paucarpata and JLByR. Figure 42 (printed
p.56) maps the lines without numbers.

**Corridor loads, busiest section, AM peak 2017 (Table 8, printed p.38, PDF 39),
passengers/h:**

| Corridor | Section | North/East-bound | South/West-bound | Total |
|---|---|---:|---:|---:|
| 1 | Alcides Carrión (Venezuela - Los Incas) | 9,545 | 2,986 | 12,531 |
| 1 | Av. Aviación / Ejército | 3,585 | 5,601 | 9,186 |
| 2 and 3 | Av. Los Incas (Vidaurrazaga - Alcides Carrión) | 1,205 | 6,352 | 7,557 |
| 4 | Av. Progreso | 3,433 | 1,040 | 4,473 |
| 5 | Av. Juan de la Torre | 3,774 | 5,153 | 8,927 |
| 5 | Av. Álvarez Thomas, Chilina | 528 | 4,380 | 4,908 |
| 6 | Av. Mariscal Castilla (Óvalo - Independencia) | 5,819 | 1,747 | 7,566 |
| 7 | Av. Avelino Cáceres (Incas - Vidaurrazaga) | 1,804 | 1,161 | 2,965 |

(Corridors 2 and 3 carry the same figures in the PMUS table.)

**Not in the PMUS:** no zonal or district-to-district O-D table, no trip purposes for the
model, no daily totals and no peak-hour factor. The only purpose shares are on printed
pp.72-73, from a 2021 perception survey of 631 residents aged 14+, and they are reported
only for its 314 women respondents (usual purpose: work 52%, shopping 21%, leisure 8%;
printed p.72).

### 2.2 Census 2017 commuting (INEI-CEPAL 2024)

Source: INEI and CELADE-CEPAL (2024), *Perú: Migración interna y movilidad para estudiar y
trabajar en cinco áreas metropolitanas, 2007 y 2017* (the annex file is dated August 2024),
from census 2017 microdata processed with REDATAM. Its "city of Arequipa" has 21 districts:
the 19 of the coarse layer plus Quequeña and Yarabamba.

- Work, employed aged 14+ (Cuadro 4.22, p.193; Gráfico 4.15, p.194): **242,538** intra-metropolitan commuters (working in another district of the city), an intensity of **51.9%** of the employed. Extra-metropolitan: 35,291 residents work outside the city and 10,590 non-residents work in it.
- Study (Cuadro 4.1, p.121; Gráfico 4.1, p.122): **164,379** intra-metropolitan student commuters, an intensity of **49.2%**. Extra-metropolitan: 5,696 out, 14,957 in.
- The district of Arequipa is home to 6.1% of the city's employed but is the workplace of 23.1%, with 70.0% retention (p.199). The text attributes Uchumayo's positive balance (+5,279) to the Cerro Verde mine (p.199).
- The census only captures the district of residence and the district of work or study (p.5), so the finest public O-D is district to district.

The Excel annex (sheets A73 for work, A45-A47 for study by age group) gives, per district,
the balance B, the balance per 100 residents r and the retention % k. They imply:
- residents R = B / (r/100);
- people working or studying in the district W = R + B;
- stayers = k R.

Rebuilt this way, the figures reproduce the published totals exactly: 242,538 work
commuters at 51.9%, and 40,406 + 40,827 + 83,146 = 164,379 student commuters. The
per-district values are in the last five columns of the table in 2.1, and the raw annex
columns are in `od/targets/inei_2017_commuting_district.csv`. The annex balances are
fractional (e.g. 79,529.25), so INEI evidently applied some adjustment. Its method chapter
(pp.27-32) does not say which.

These are **all commuters, all modes, the whole day**. They are not PT trips in the peak.
They are still the only public, census-based measure of where Arequipa's workers and
students go. In particular, the "Workers working" and "Students studying" columns are
district-level attraction totals for the mandatory purposes.

### 2.3 Were the PMUS maps read the right way round?

Yes. The district of Arequipa's 373 PT trips/h per 1,000 residents is not a transcription
swap. Six pieces of evidence:
- **The figures say which is which.** Figure 40 is "Viajes totales generados", and its map heading reads "con distrito como **Origen**". Figure 41 is "atraídos", "con distrito como **Destino**" (printed pp.54-55).
- **The text agrees with the transcription.** "20 600 viajes/h salen de este distrito mientras que 28 700 viajes/h entran", and Cerro Colorado, Alto Selva Alegre, Paucarpata and JLByR generate "más de 10 000 viajes/h de salida" (printed p.53).
- **The census agrees with the direction.** In 15 of 19 districts, generated − attracted has the same sign as census residents − people working or studying there. The 4 exceptions are near ties: Cerro Colorado 13,945/14,251, Miraflores 5,749/5,834, Sachaca 383/384, Quequeña 0/1. Swapping the maps would make Alto Selva Alegre attract 10,073 and generate 3,615, while the census has twice as many of its commuters living there (67,004) as working or studying there (33,775).
- **The excess is in the origins, and only in the centre.** PMUS attracted trips are 14% of the census workers and students *at destination* in Arequipa, within the 0-22% range of the other districts. PMUS generated trips are **44%** of Arequipa's *resident* workers and students in a single hour, against 0-17% elsewhere (median about 7.5%).
- **PMUS origins look like activity locations.** Across 19 districts, PMUS generated trips correlate with census workers and students *by destination* (Pearson 0.93, Spearman 0.92) more than *by home* (0.72, 0.88).
- **It is not specific to public transport.** Arequipa also originates 9,300 car and 11,100 taxi trips/h (printed p.53), and car trips are not bus transfers.

The PMUS does not say how its trips are counted. The possible explanations, which only the
model itself can tell apart (section 7):
1. trip legs counted as trips, with transfers in the centre of a radial network without fare integration (printed p.11);
2. non-home-based trips in the peak hour;
3. trip ends shifted when the 2017 matrices were adjusted to the 2021 counts at 5 points (printed p.51);
4. how the model's zones were grouped into districts.

Either way, the PMUS district figures are **not residence-based productions**. They are
therefore used only for validation (section 5). Generation and attraction come from the
census (section 3).

## 3. Method

Trip generation from the census, then distribution with a doubly constrained gravity
model, i.e. Wilson's entropy-maximising model (Wilson, 1967; 1970; Ortúzar & Willumsen,
2011, ch. 4-5). It runs on the 125 coarse zones, with times from `graph_coarse.json`.
There are no mode-choice or assignment steps: the matrix is **public-transport demand in
the AM peak hour**, scaled to the PMUS total.

### 3.1 Productions: workers and students by home district

P_d = Σ_g w_g L_{g,d}, where L_{g,d} is the census 2017 count of group g living in
district d, from the INEI-CEPAL annex (2.2). The groups are:
- work: employed aged 14+;
- students aged 3-12, 13-18 and 19+.

- **Weights.** `PURPOSE_WEIGHTS` w_g = 1 for every group. No source gives group-specific public-transport or peak-hour rates for Arequipa, so every commuter counts the same. (Young pupils probably walk more; a lower w for 3-12 would express that once a source supports it.)
- **Scaling.** Productions are scaled so they sum to **98,010**, the PMUS AM-peak PT total. Attractions are scaled to the same total.
- **Inside a district.** The district total is shared among its (coarse zone, district) pairs by the population of their census blocks. District totals are therefore exact.
- **Districts left out.** Quequeña and Yarabamba have no blocks in the metro box. Before scaling, that leaves 796,848 commuters by home and 798,956 by destination in the 19 districts.

**Why the census.** It is a complete count, and it is the same source for both trip ends.
It is residence-based, which is what a production is, and it is consistent with the census
blocks the zones are built from. Morning-peak travel is dominated by the mandatory
purposes it covers.

**What it leaves out:**
- non-mandatory trips (shopping, health) and non-home-based trips;
- commuters from outside the city (10,590 workers and 14,957 students come in daily, 2.2);
- district differences in PT use and in peak-hour timing: a uniform scaling assumes both are the same everywhere.

### 3.2 Attractions: the same people by district of work or study

A_d = Σ_g w_g W_{g,d}, where W_{g,d} is the census count of group g working or studying
in district d. Inside a district it is shared by purpose-specific proxies:

| Group | Census total at destination | Proxy in v1 | Better proxy, once available |
|---|---:|---|---|
| work 14+ | 466,945 | OSM mix: offices 0.25, shops 0.20, markets 0.15, health 0.10, food 0.10, industrial land 0.10, schools 0.05, universities 0.05 (first guess) | CENEC 2022 employment by zone (request) |
| study 3-12 | 145,256 | ESCALE enrolment: inicial, primaria, especial (`NIV_MOD` A1-A5, B0, E0-E2) | (fallback without the padrón: OSM school counts) |
| study 13-18 | 81,817 | ESCALE enrolment: secundaria (F0) | (fallback: OSM school counts) |
| study 19+ | 107,278 | OSM universities and colleges 0.7 + ESCALE higher non-university, CETPRO and CEBA enrolment 0.3 (K0, P0, T0, S0, M0, L0, D1, D2) | SUNEDU enrolment by campus: universities are not in the padrón |

(The table's totals are for the 21 census districts.)

How the proxies are applied:
- **Alternatives.** Each group's proxy setting is a list of weighted mixes, separated by `|`. The first mix whose proxies all have data is used. Without the padrón, the study groups fall back to OSM school counts, but v1 sets `SCHOOLS_REQUIRED=true`, so a missing padrón stops the run instead.
- **Fallback.** A district with none of its proxy is shared by population, and this is reported. In v1 this happens for study 19+ in 5 districts (Chiguata, Mollebaya, Sabandía, Sachaca and Uchumayo, with no university or college in OSM and no institute in the padrón within 1 km of their blocks) and for study 13-18 in Chiguata.
- **What the weights decide.** District totals come from the census, so the proxies only decide the distribution *inside* districts. The work mix is still a guess, which is why the ensemble varies it (section 6).

### 3.3 Time, distance and deterrence

f = exp(−β t_ij), where t_ij is the bus time between zone medoids. It is the shortest
path on `graph_coarse.json`, whose times are calibrated to the PMUS 7.3 km/h commercial
speed, stops included. Walking access is optional. It is a separable term that the
balancing absorbs, so it acts only through the calibrated β. A constant waiting time is
absorbed the same way.

**Distance.** Each coarse link gets the street length of the fastest fine-level path
between its two medoids (`graph_tndp.json`). A trip's distance is summed along the same
coarse fastest path as its time.

**Medoid routing.** Paths through intermediate medoids are a median 12% slower than the
fine-level shortest path between the same medoids (range 0-129%). Both time and distance
are therefore somewhat overstated for multi-link trips.

**Intrazonal trips.** Their time and distance are 0.5 × those to the nearest zone
(`INTRAZONAL_FACTOR`).

**β rules** (`BETA`). Every rule with a target is calibrated and reported on every run:

| Rule | Target | Source |
|---|---|---|
| `time` | mean trip time 34 min | PMUS M-10, on board and stops |
| `distance` | mean trip distance 3.4 km | PMUS M-8 |
| `census_stay` (reference only) | the census share of commuters staying in their own district, 49.3% | INEI-CEPAL annex, all modes, purpose-weighted |
| `median` | ln 2 / P×A-weighted median time | the optimizer's old placeholder |

Each statistic is monotonic in β, so `gravity.calibrate` finds β by bisection on log β,
with a full Furness balancing at every step.

### 3.4 Balancing, intrazonal trips, period

- **Balancing.** Doubly constrained Furness / IPF (Furness, 1965; it converges for a positive seed, Evans, 1970), to a relative error of 1e-9.
- **Intrazonal trips are kept in the balancing.** The coarse zones average about 8,000 people, and their fine zones lie up to 52 min by bus from the medoid. Dropping the diagonal would push those trips onto other pairs. The optimizer zeroes the diagonal itself. `INTRAZONAL=drop` is available for comparison.
- **Period: the AM peak hour, 06:45-07:45.** That is the period of every Arequipa target. The matrix is not symmetrised (inbound to the centre in the morning).

## 4. Calibration results

These come from the v1 settings (`od/od.env`): census productions and attractions, OSM
work proxies, school enrolment from the Censo Educativo 2025 padrón, 2017 populations. Times are in minutes on the coarse graph,
distances in km along the same paths.

| Rule | β (1/min) | Mean time | Median time | Mean distance | Median distance | Intrazonal | Within district |
|---|---:|---:|---:|---:|---:|---:|---:|
| **time** (34 min) | **0.0594** | 34.0 min | 28.3 min | 4.62 km | 3.82 km | 10.2% | 38.2% |
| **distance** (3.4 km) | **0.1217** | 25.0 min | 19.1 min | 3.40 km | 2.53 km | 18.5% | 52.5% |
| census_stay (reference) | 0.1008 | 26.7 min | 20.4 min | 3.63 km | 2.78 km | 16.3% | 49.3% |
| median (placeholder) | 0.0099 | 66.7 min | 59.7 min | 9.11 km | 7.99 km | 1.8% | 13.0% |

Trip-time distribution (share of trips):

| Rule | 0-10 min | 10-20 min | 20-30 min | 30-40 min | 40-50 min | 50-60 min | 60-90 min | 90+ min |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| time | 15% | 21% | 17% | 14% | 11% | 8% | 11% | 4% |
| distance | 26% | 27% | 17% | 11% | 7% | 5% | 6% | 1% |
| census_stay | 23% | 26% | 17% | 12% | 8% | 5% | 7% | 2% |
| median | 3% | 7% | 9% | 10% | 11% | 10% | 25% | 25% |

Trip-distance distribution (share of trips):

| Rule | 0-1 km | 1-2 km | 2-3 km | 3-4 km | 4-5 km | 5-7 km | 7-10 km | 10+ km |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| time | 10% | 15% | 14% | 12% | 12% | 15% | 12% | 8% |
| distance | 19% | 22% | 16% | 11% | 9% | 10% | 7% | 4% |
| census_stay | 17% | 21% | 16% | 12% | 10% | 12% | 8% | 5% |
| median | 2% | 4% | 6% | 7% | 8% | 15% | 21% | 37% |

What the calibration shows:
- **The two PMUS targets disagree.** The distance-calibrated β is 2.05 times the time-calibrated one.
  - At the time β, the mean trip is 4.62 km in 34 min, 8.2 km/h door to door on this network.
  - At the distance β, the mean trip takes 25.0 min.
  - The PMUS pair (3.4 km in 34 min) implies 6.0 km/h, slower than its own 7.3 km/h commercial speed.
  - Two likely reasons: the PMUS model's smaller zones give it more very short trips, and the PMUS distance may be measured differently (unknown). No choice of β can match both targets on this network.
- **The census reference falls in between.** The β that reproduces the census within-district share (0.101) lies between the two PMUS values, closer to the distance one.
- **The placeholder rule is far off.** It gives β = 0.0099, a sixth of the time-calibrated value. Trips then average 67 min, twice the PMUS mean, and only 13% stay within their district.

## 5. Validation (v1, 2017 base)

All figures are for the v1 central matrix (`od_v1_central.json`) unless a table says
otherwise:
- census productions and attractions, scaled to 98,010 PT trips/h;
- β = 0.059429/min, calibrated to the PMUS mean trip time;
- OSM work proxies, and school enrolment from the Censo Educativo 2025 padrón.

The PMUS figures are scaled to the same total. "Stay" is the share of a district's trips
that end in the same district.

### 5.1 Calibration targets and results

| Quantity | Target | Source | v1 result | Role |
|---|---|---|---|---|
| Total PT trips, AM peak hour | 98,010 | PMUS printed p.51 | 98,010 | imposed (scaling) |
| Productions by district | census 2017 workers + students by home district | INEI-CEPAL 2024, annex A73, A45-A47 | reproduced to < 1e-9 | imposed (Furness) |
| Attractions by district | census 2017 workers + students by district of work or study | same | reproduced to < 1e-9 | imposed (Furness) |
| Mean PT trip time, on board and stops | 34 min | PMUS Table 29, M-10 | 34.0 min (β = 0.059429) | **calibrated** |
| Mean PT trip distance | 3.4 km | PMUS Table 29, M-8 | 4.62 km | reported; not reachable together with the time target (section 4) |
| Share of trips staying in their district | ≤ 49.3% (census, all modes, an upper bound for PT) | INEI-CEPAL 2024 | 38.2% | validation |
| Furness convergence | relative error < 1e-9 | | 62 iterations, 9.1e-10 | numerical |

Other figures of the central matrix:
- median trip time 28.3 min, median distance 3.82 km;
- 10.2% of trips are intrazonal;
- the distributions are in section 4.

### 5.2 Generation and attraction against the PMUS maps

The PMUS does not enter the model, so this is an independent check:

| | Pearson r | Spearman ρ |
|---|---:|---:|
| Attractions by district vs PMUS PT trips attracted | **0.962** | **0.911** |
| Productions by district vs PMUS PT trips generated | 0.707 | 0.864 |
| Productions, sensitivity variant with the centre's non-home origins (5.5) | 0.956 | 0.938 |

| District | Productions | PMUS generated | Attractions | PMUS attracted |
|---|---:|---:|---:|---:|
| Arequipa | 5,697 | 20,620 | 24,961 | 28,765 |
| Alto Selva Alegre | 8,241 | 10,090 | 4,143 | 3,623 |
| Cayma | 8,937 | 5,554 | 6,507 | 4,660 |
| Cerro Colorado | 18,530 | 13,968 | 14,668 | 14,282 |
| Characato | 1,253 | 712 | 618 | 344 |
| Chiguata | 265 | | 206 | |
| Jacobo Hunter | 4,564 | 4,068 | 2,565 | 3,565 |
| Mariano Melgar | 5,804 | 6,792 | 3,875 | 3,900 |
| Miraflores | 5,895 | 5,759 | 4,117 | 5,847 |
| Mollebaya | 450 | 9 | 212 | 0 |
| Paucarpata | 12,439 | 10,418 | 8,326 | 7,568 |
| Sabandía | 350 | 221 | 252 | 187 |
| Sachaca | 2,325 | 384 | 2,071 | 385 |
| Socabaya | 7,179 | 4,335 | 4,348 | 3,314 |
| Tiabaya | 1,444 | 777 | 1,420 | 517 |
| Uchumayo | 1,300 | 44 | 1,699 | 66 |
| Yanahuara | 2,410 | 1,917 | 5,478 | 2,072 |
| Yura | 3,091 | 1,358 | 2,045 | 1,101 |
| José Luis Bustamante y Rivero | 7,838 | 10,982 | 10,499 | 17,813 |

The table groups zones by their main district. Zone 48 (Characato) holds a small piece of
Sabandía, so 17 attracted trips appear under Characato's zone label that belong to
Sabandía by block district; the census totals by block district are reproduced exactly.

**Attractions** agree well. The largest differences are JLByR (the model has 41% fewer)
and Yanahuara (2.6 times more). For Yanahuara, the census counts 21,350 people working and
24,481 studying there.

**Productions** differ mainly in the centre (5.5). Peripheral districts that the PMUS
almost empties (Sachaca, Uchumayo, Mollebaya) keep their census residents.

### 5.3 Desire lines into the centre

The PMUS reports more than 2,500 PT trips/h **per direction** between the district of
Arequipa and each of these four districts (printed p.55). Trips/h in v1:

| District | Central: to centre | Central: from centre | Ensemble range: to centre | Sensitivity variant: to centre | Sensitivity variant: from centre |
|---|---:|---:|---:|---:|---:|
| Cerro Colorado | 2,264 | 141 | 1,603-2,478 | 1,919 | 460 |
| Alto Selva Alegre | 3,119 | 141 | 3,038-3,260 | 2,644 | 548 |
| Paucarpata | 3,249 | 247 | 3,030-3,342 | 2,754 | 921 |
| José Luis Bustamante y Rivero | 2,260 | 605 | 2,136-2,294 | 1,916 | 1,721 |

- **Inbound:** the central matrix reaches 2,500 for Alto Selva Alegre and Paucarpata, and is about 10% short for Cerro Colorado and JLByR.
- **Outbound:** all four flows are far below the PMUS. The cause is the centre-origins gap of 5.5.
- **Across the ensemble:** the Cerro Colorado → centre flow is the most sensitive to β. It falls to about 1,600 at β × 1.69.

### 5.4 Share of trips staying in their district: model vs census

The census share is all modes, purpose-weighted over workers and students, and includes
people who work at home. A public-transport matrix should therefore stay **below** it.

| District | Model (v1 central) | Census, work + study | Census, work | Census, study |
|---|---:|---:|---:|---:|
| Arequipa | 60.8% | 70.1% | 69.9% | 70.5% |
| Alto Selva Alegre | 28.9% | 40.8% | 37.9% | 44.6% |
| Cayma | 31.5% | 47.4% | 44.8% | 51.1% |
| Cerro Colorado | 56.2% | 58.4% | 58.4% | 58.4% |
| Characato | 19.9% | 38.5% | 42.5% | 32.8% |
| Chiguata | 10.9% | 54.9% | 62.5% | 41.8% |
| Jacobo Hunter | 31.3% | 47.6% | 42.8% | 54.0% |
| Mariano Melgar | 23.3% | 45.7% | 43.0% | 49.8% |
| Miraflores | 17.1% | 41.9% | 42.9% | 40.3% |
| Mollebaya | 14.8% | 39.2% | 44.6% | 30.3% |
| Paucarpata | 38.7% | 48.2% | 47.3% | 49.5% |
| Sabandía | 8.4% | 36.4% | 38.8% | 33.0% |
| Sachaca | 25.2% | 42.1% | 41.5% | 43.0% |
| Socabaya | 31.0% | 44.3% | 43.1% | 46.0% |
| Tiabaya | 43.3% | 56.3% | 55.5% | 57.3% |
| Uchumayo | **80.5%** | 54.1% | 55.3% | 52.6% |
| Yanahuara | 19.9% | 39.2% | 38.2% | 40.6% |
| Yura | 43.8% | 52.3% | 46.5% | 61.0% |
| José Luis Bustamante y Rivero | 39.1% | 43.9% | 43.0% | 45.1% |
| **City** | **38.2%** | **49.3%** | 48.1% | 50.8% |

The city row's census shares are 100 − the INEI intensities (51.9% for work, 49.2% for
study). The 49.3% combined share is over the 19 districts of the layer.

- The model is below the census bound in **18 of 19 districts**.
- Across districts: Pearson r = 0.71, Spearman ρ = 0.73, mean difference 17 points.
- The exception is Uchumayo. It is remote from the rest of the network and holds a large work attraction: industrial land, and the census attributes its worker inflow to the Cerro Verde mine (INEI-CEPAL 2024, p.199).
- The single-zone districts (Chiguata, Mollebaya, Sabandía) and Characato (2 zones) have the lowest model shares. Their residents' trips leave a single coarse zone, which is to be expected at this zoning.

### 5.5 Known gap: origins in the centre

- **The gap.** The PMUS has 20,585 PT trips/h *originating* in the district of Arequipa in the AM peak (20,620 scaled), the census-based matrix 5,697. This gap of **14,923 trips/h** is the main known weakness of v1.
- **Why the census can't fill it.** It is not a reading error (2.3). Census workers and students *living* in the district cannot produce it: there are only 46,315 of them, so the PMUS figure would mean 44% of them leave by PT within one hour.
- **What could explain it.** Non-home-based trips, trip legs counted at transfers, or trip ends moved when the PMUS matrices were adjusted to counts. Only the PMUS model can tell these apart (section 7).
- **The consequence.** The flows *out of* the centre in the morning (5.3) are far below the PMUS.

**Sensitivity variant** (`od_v1_sensitivity_nhb_centre.json`, labelled as such in the file). It adds the 14,923 trips as non-home-based origins:
- the origins are shared among the district's zones by attraction;
- destinations are by attraction with the same β (origin-constrained);
- the home-based part is scaled down to 83,087, so the total stays 98,010.

Its results:
- productions vs PMUS rise to r = 0.956 (from 0.707), and attractions stay at r = 0.955;
- the outbound desire lines rise to 460-1,721 trips/h;
- the inbound ones fall by 15%, to 1,916-2,754, because the home-based part shrinks;
- mean trip time 31.5 min, and 41.7% of trips stay within their district (central: 38.2%).

The added trips stay in the centre district at 61.0%, close to the 60.8% of the centre's
home-based trips. So the per-district stay shares of 5.4 barely change (Arequipa 60.8% →
60.9%).

Neither version matches all the PMUS desire lines. The central matrix fits the inbound
morning commute; the variant fits the PMUS trip ends.

### 5.6 Robustness across the ensemble

44 members: β × {0.85, 1, 1.35, 1.69} × 11 work-proxy weight sets. Draw 00 is the central
weights; draws 01-10 are Dirichlet draws around them, concentration 50, seed 1. The weights
range from 0.13 to 0.30 (offices), 0.17 to 0.36 (shops) and 0.10 to 0.20 (markets), and the
rest scale similarly. The study proxies (school enrolment) are not varied.

| β multiplier | β (1/min) | Mean time (min) | Mean distance (km) | Within district | Stay vs census, Spearman | Attractions vs PMUS, Pearson |
|---:|---:|---:|---:|---:|---:|---:|
| 0.85 | 0.0505 | 36.7-37.2 | 4.99-5.06 | 34.5-34.8% | 0.72-0.74 | 0.961-0.964 |
| 1 (central) | 0.0594 | 33.7-34.2 | 4.58-4.65 | 38.1-38.4% | 0.72-0.74 | 0.961-0.964 |
| 1.35 | 0.0802 | 29.1-29.6 | 3.95-4.03 | 44.6-45.0% | 0.73-0.74 | 0.961-0.964 |
| 1.69 | 0.1004 | 26.4-27.0 | 3.59-3.67 | 49.1-49.5% | 0.76-0.77 | 0.961-0.964 |

- **β dominates the spread.** The weight draws move the mean time by about 0.5 min within a β level.
- **The attraction fit does not depend on β.** It is fixed by the census district totals.
- **β × 1.69 reaches the census all-mode bound** (49.3%), so the ensemble brackets the plausible range of β from both sides.

### 5.7 Under the other β rules

| Rule | Stay vs census, Pearson / Spearman | Mean abs. difference | Districts where model > census | Desire lines to centre (CC, ASA, Pauc., JLByR) | From centre |
|---|---|---:|---:|---|---|
| time (v1) | 0.71 / 0.73 | 17.3 pts | 1 (Uchumayo) | 2,264 / 3,119 / 3,249 / 2,260 | 141 / 141 / 247 / 605 |
| distance | 0.78 / 0.79 | 10.9 pts | 8 | 1,429 / 3,305 / 3,036 / 2,122 | 13 / 32 / 64 / 311 |
| census_stay | 0.76 / 0.77 | 11.0 pts | 8 | 1,625 / 3,254 / 3,054 / 2,184 | 30 / 53 / 100 / 402 |
| median (old placeholder) | 0.68 / 0.47 | 39.1 pts | 0 | 4,087 / 2,325 / 3,331 / 2,091 | 668 / 248 / 482 / 645 |

The distance and census-stay βs follow the census stay pattern more closely, but they
exceed the all-mode share in 8 districts: Arequipa, Cerro Colorado, Paucarpata, Sachaca,
Tiabaya, Uchumayo, Yura and JLByR. That is why v1 uses the time β (section 6).

## 6. The v1 matrices (2017 base)

**Decisions:**
- **Central matrix:** census productions and attractions; attractions spread inside districts by OSM points of interest (work) and by Censo Educativo 2025 school enrolment (study); β calibrated to the PMUS 34-min mean trip time (0.059429); intrazonal trips kept in the balancing; base year 2017.
- Why the time β:
  1. The graph's times are calibrated to the same PMUS speed.
  2. The distance β pushes PT trips above the census all-mode within-district share in 8 districts.
  3. The time β keeps the PMUS's large inbound desire lines.
- Every v1 file carries `"status": "v1 (2017 base)"` and `"provisional": false`.

| File | What | In git |
|---|---|---|
| `od_v1_central.json`, `od_v1_central_demand.txt` | The central matrix and its n × n text matrix for the optimizer | **yes** |
| `od_v1_beta<m>_draw<NN>.json` / `_demand.txt` | 44 ensemble members: β multiplier m ∈ {0.85, 1, 1.35, 1.69}, weight draw NN = 00-10 (00 = central weights; `beta1_draw00` equals the central matrix) | no (11 MB), rebuilt from the seed |
| `od_v1_sensitivity_nhb_centre.json` / `_demand.txt` | **Sensitivity variant**: + 14,923 non-home-based origins in the centre (5.5). Its `variant` field says so | no, rebuilt |
| `od_v1_ensemble.json` | Manifest: seed, multipliers, each member's β, weights, summary and the SHA-1 of its text matrix, plus the central matrix and the variant | **yes** |

**Rebuilding.** `python od/build_od.py` rebuilds everything in about 20 s, from the
committed inputs plus the padrón of 6.1. It prints how many members match the manifest
hashes. A rebuild on 2026-12-15 gave 44 of 44 identical, with the central matrix and
variant byte-identical. Each member file records its β multiplier, β, draw, seed and
weights.

### 6.1 School enrolment: the file v1 needs

**Where to get it.**
1. Download `00_Padron.zip` (11 MB) from the Censo Educativo 2025 folder of MINEDU ESCALE: <https://escale.minedu.gob.pe/documents/inicio/Bases%20de%20datos/A.%20Censo%20Educativo/2025/00_Padron.zip>. Its dictionary is in the same folder (`00_Diccionario marco censal 2025.pdf`).
2. Unzip `Padron.dbf` (144 MB) into `data/escale/`, which is git-ignored.
3. Run `python od/build_od.py`.

**Not the weekly padrón.** The "Padrón de IIEE" page
(<https://escale.minedu.gob.pe/web/inicio/padron-de-iiee>) links weekly snapshots such as
`Padron_web_20261203.zip`. Its `Padron_web.dbf` has the same schools, levels and
coordinates but **no enrolment column** (`TALUM`), so it cannot weight schools by
students. The loader refuses it.

**Files used for v1** (downloaded 2026-12-15):

| File | SHA-1 |
|---|---|
| `00_Padron.zip` | `38f15d9e679b4cf4c1e7630e6c0453b5536a9383` |
| `Padron.dbf` | `1ee48c2274a02608e4c9a4f7eb1410b83672c062` |

The `.dbf` hash is also recorded in every output, in `inputs_report.schools.sha1`. ESCALE
may republish the file; a different hash means a different padrón and different matrices.

**Safeguard.** v1 sets `SCHOOLS_REQUIRED=true`, so without the padrón in `data/escale/` the
script stops and prints the download URL. It never silently builds a matrix without
enrolment. (`SCHOOLS_REQUIRED=false` falls back to OSM school counts.) A file elsewhere can
be given for one run: `python od/build_od.py od/od.env SCHOOLS=path/to/Padron.dbf`.

**What it covers.**
- The padrón lists 3,264 active school services with 316,886 students in the province of Arequipa.
- 2,985 services within 1 km of the metro blocks are used: 159,936 students in inicial, primaria and especial; 96,925 in secundaria; 42,437 in higher non-university education, CETPRO and CEBA.
- One row of the national file was skipped (no coordinates or students).
- Universities are not in the padrón; OSM universities and colleges carry 70% of the 19+ attraction.

**Effect of enrolment** (the previous v1 commit `3ab0710` used OSM school counts; same seeds):

| | OSM school counts (`3ab0710`) | v1 with enrolment |
|---|---:|---:|
| β (calibrated to 34 min) | 0.059758 | **0.059429** (−0.6%) |
| Trips that change cell | | 4.8% |
| Cell correlation | | 0.9945 |
| Largest change in one cell | | 52 trips/h |
| Zone attractions (zones with ≥ 10 trips): median / 90th percentile change | | 10.7% / 38.2% |
| Largest change in one zone's attraction | | 685 trips/h |
| Zone productions | | unchanged |
| Mean time / mean distance / within district | 34.0 min / 4.62 km / 38.2% | 34.0 min / 4.62 km / 38.2% |
| Desire lines to the centre (CC, ASA, Pauc., JLByR) | 2,243 / 3,108 / 3,257 / 2,266 | 2,264 / 3,119 / 3,249 / 2,260 |
| Districts where study 19+ falls back to population | 9 | 5 (and study 13-18 in Chiguata) |

Enrolment redistributes study attractions **inside** districts: a tenth of the typical
zone's attraction, more where large schools sit. District totals, the validation of
section 5 and the trip-length statistics barely change.

The padrón is from 2025, so it describes where schools are now, applied to the 2017
commuter totals.

### 6.2 2025 scenario (ready, not built)

`od/v1_2025.env` is ready. It is the central setting with three changes:
- `DISTRICT_POPULATION=targets/census_2025_district_population.csv`: each district's residents (blocks and census commuters by home) are scaled by 2025 / 2017. Destinations keep their 2017 census totals.
- `BETA=file:../od_v1_central.json`: **β frozen** at the value of the 2017 central matrix, now **0.059429** (with enrolment). It is read from the file, so it follows any rebuild of the base.
- `TOTAL_TRIPS=107300`: 98,010 × 179,000 / 163,540, the PMUS projection for 2024 (printed p.10).

It uses the same padrón (`SCHOOLS_REQUIRED=true`) and writes `od_v1_2025_central.json`,
labelled "v1 2025 scenario (2017 base, census 2025 residents)", with no ensemble.

To build it, copy `od/targets/census_2025_district_population.template.csv` to
`census_2025_district_population.csv`, fill in the 19 populations, and run `python
od/build_od.py od/v1_2025.env`. Until the file exists, the script stops with a message
saying so.

The scenario was tested end to end on 2026-12-15 with made-up populations (output not kept):
- β frozen at 0.059429;
- total 107,300;
- residents scaled as expected.

Validation stays on the 2017 base, because every comparison source is 2017.

## 7. Open questions and data to get manually

**Open questions:**
1. **Centre origins (5.5).** The ~15,000 extra PMUS origins/h in the district of Arequipa: real non-home-based trips, or transfer legs or adjustment artefacts? This decides between the central matrix and the sensitivity variant. Only the PMUS model or its survey database can answer it (data item 2).
2. **Purpose weights.** Pupils aged 3-12 probably use PT in the peak less than workers do (70-82% stay in the large residential districts, annex A45). v1 counts every commuter the same. A weight needs a source (item 6).
3. **Home workers** in the census "same district" share. A REDATAM cross-tab of place of work = home, if the variable exists, would tighten the bound of 5.4.
4. **Time vs distance target.** The PMUS M-8 and M-10 disagree (section 4). How was M-8 measured?
5. **Medoid routing** overstates multi-link times and distances (median +12%). β × 0.85 in the ensemble covers it. Costs on the fine graph would remove it.
6. **Cross-boundary commuters** (about 25,500 in, 41,000 out daily) are not modelled.
7. **Uchumayo, Sachaca, Mollebaya:** nearly absent from the PMUS maps, present in the census.
8. **Peak hour or peak period** for the optimizer (needs a factor: item 6).

**Data to get (in order of value):**
1. **District-to-district commuting from census 2017 (REDATAM),** <https://censos2017.inei.gob.pe/redatam/>: the person variables for district of work and of study, crossed with district of residence. This is the observed O-D of the same people v1 distributes, and it would let β be calibrated directly. If the web tool does not expose the variables, ask INEI.
2. **The PMUS model matrices and technical support reports** (IMPLA, MPA/SITransporte). They answer questions 1, 4 and 7.
3. **Census 2025 district populations** (INEI; the gob.pe page blocked automated fetching): fill the template, then build the 2025 scenario (6.2).
4. **CENEC 2022 employment by district or zone** (INEI request): replaces the OSM work mix, the least observed input. Its weights are what the ensemble draws vary.
5. **PDM / PAT 2025-2045 (IMPLA)**, if published: "matriz origen-destino", "encuesta domiciliaria", "zonas de transporte".
6. The 2007 ALG household survey and the SNIP 77545 study (MPA): rates by purpose and age, and the peak factor.
7. Optional: SUNEDU enrolment by campus (universities, the main 19+ attraction, not in the padrón), RENIPRESS with coordinates.

The ESCALE padrón with enrolment is no longer on this list. It is public and part of v1
(6.1).

## 8. Code

```
python od/build_od.py [settings.env] [KEY=VALUE ...]       # default od/od.env
python od/build_od.py od/v1_2025.env                        # 2025 scenario, once its file exists
```

`KEY=VALUE` arguments override the settings file for one run, e.g. `SCHOOLS=...`,
`OUTPUT_DIR=...` or `ENSEMBLE_BETA_FACTORS=` (empty: no ensemble). v1 needs the padrón in
`data/escale/` (`SCHOOLS_REQUIRED=true`; 6.1).

| File | Contents |
|---|---|
| `od/build_od.py` | The pipeline, in order: read the census commuting and the coarse layer; share productions and attractions inside districts; compute times and distances; calibrate β under every rule; balance; validate by district; write the central matrix, the sensitivity variant, the ensemble and the manifest; report the change against the matrix being replaced |
| `od/gravity.py` | Furness balancing, generic β calibration (bisection to a target statistic), weighted median, histograms |
| `od/pois.py` | OSM POI download and categories; the ESCALE padrón loader (`find_school_file`, `school_points`, `ENROLMENT_GROUPS`); aggregation of points to (coarse zone, district) by nearest census block |
| `od/od.env` | v1 settings, each documented |
| `od/v1_2025.env` | The 2025 scenario (6.2) |
| `od/targets/` | INEI census commuting (input), PMUS district maps (validation), census 2025 template, README of sources |
| `data/osm_pois.json` | POI cache (downloaded 2026-12-14), committed for reproducibility |
| `data/escale/` | The ESCALE padrón `Padron.dbf` (git-ignored, 144 MB; download in 6.1) |

**Each `od_*.json`** has:
- `status`, `provisional`, `variant` (central, ensemble member, or sensitivity variant with its description), `units`;
- `zones` (ids in matrix order, matching `zones_coarse.json`) and `zone_district`;
- `settings`: the proxies used, the enrolment file, β with its rule and description;
- `productions` and `attractions` (row and column sums);
- `checks`: mean and median time and distance, intrazonal and within-district shares, histograms, Furness convergence;
- `beta_comparison` (central only);
- `validation` (per district, correlations, desire lines);
- `inputs_report`;
- `ensemble_member` or `sensitivity`, where it applies;
- `matrix`.

`od_*_demand.txt` is the same matrix as the optimizer's `read_matrix` loads it, verified as
125 × 125.

**Determinism.** Same inputs and seed give byte-identical files, checked by SHA-1 and by
the manifest. The OSM cache is dated, and the padrón file is named in the output with its
SHA-1 (`inputs_report.schools`).

## 9. References

- Cascetta, E. (2009). *Transportation Systems Analysis: Models and Applications* (2nd ed.). Springer.
- EGIS & Rupprecht Consult (2022). *Plan de Movilidad Urbana Sostenible de Arequipa 2022-2042*. Municipalidad Provincial de Arequipa / IMPLA, MobiliseYourCity. Document of 2022-10-23.
- Evans, A. W. (1970). Some properties of trip distribution methods. *Transportation Research*, 4(1), 19-36.
- Furness, K. P. (1965). Time function iteration. *Traffic Engineering and Control*, 7(7), 458-460.
- Hyman, G. M. (1969). The calibration of trip distribution models. *Environment and Planning*, 1(1), 105-112.
- INEI & CELADE-CEPAL (2024). *Perú: Migración interna y movilidad para estudiar y trabajar en cinco áreas metropolitanas, 2007 y 2017*. Lima: INEI.
- Municipalidad Provincial de Arequipa (2015). *Actualización del Plan Regulador de Rutas*. Gerencia de Transporte Urbano y Circulación Vial.
- Ortúzar, J. de D., & Willumsen, L. G. (2011). *Modelling Transport* (4th ed.). Wiley. Ch. 4 (trip generation), ch. 5 (trip distribution: gravity, Furness, calibration).
- Wilson, A. G. (1967). A statistical theory of spatial distribution models. *Transportation Research*, 1(3), 253-269.
- Wilson, A. G. (1970). *Entropy in Urban and Regional Modelling*. Pion.
- Zhao, Y., & Kockelman, K. M. (2002). The propagation of uncertainty through travel demand models: An exploratory analysis. *The Annals of Regional Science*, 36(1), 145-163.
