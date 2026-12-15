# O-D matrix for the coarse zones: data, method and plan

The optimizer (nsga-2-test) needs an origin-destination (O-D) demand matrix between the
125 coarse zones of [coarse_zoning.md](coarse_zoning.md). No real O-D matrix for Arequipa
is public. This document plans an **estimated** matrix: a doubly constrained gravity
(entropy-maximising) model on the coarse graph, calibrated to public figures.

**Status: research and preparation.** `od/build_od.py` runs end to end, but every matrix
it writes is labelled **provisional** (`"provisional": true` in the file) until the
calibration targets of section 2 have been checked (open questions in section 4). Draw no
conclusions from the provisional matrices, nor from the optimizer's old placeholder
(gravity with production = attraction = population, beta = ln 2 / median time).

Every figure here gives its source, year and page. All web sources were accessed on
**2026-12-14**. "Printed p." is the page number printed on the page; the PDF page is given
when it differs.

Contents:
1. [Data inventory](#1-data-inventory)
2. [Figures extracted](#2-figures-extracted)
3. [Proposed method](#3-proposed-method)
4. [Open questions and data to get manually](#4-open-questions-and-data-to-get-manually)
5. [Code](#5-code)
6. [References](#6-references)

## 1. Data inventory

Uses: **P** = trip production, **A** = trip attraction, **C** = calibration or validation target.

| Source | What it gives | Spatial unit | Year | How to get it | Licence | Effort | Use |
|---|---|---|---|---|---|---|---|
| **PMUS Arequipa 2022-2042** (EGIS-Rupprecht for MPA/IMPLA, document of 2022-10-23) | AM-peak trips by mode (163,540 trips/h; 98,010 by public transport, PT), mode split, **PT trips generated and attracted per district**, desire lines, mean trip time and length by mode, corridor loads, commercial speed | District (19 districts); the model has its own transport zones, not published | 2017 base-year model, adjusted with 2021 counts and O-D surveys | Direct PDF download: <https://www.mobiliseyourcity.net/sites/default/files/2024-04/2022-10-23_Documento_PMUS-AQP_VFinal%28Word97%29.pdf> (202 pages) | No licence stated; public EU-funded report, cite it | **Done** (section 2.1) | P, A, C |
| PMUS technical support reports ("Informes Técnicos de Soporte", ITS) and the transport model itself (zoning, calibrated 2017 matrices, 2021 O-D survey database) | The real zonal O-D matrices behind the figures above | PMUS transport zones | 2017 / 2021 | Not public. The PMUS (printed p.10) says they are separate documents. The capacity4dev library pages that might hold them returned HTTP 403/429 to automated fetches (not retried). Ask IMPLA, MPA (Gerencia de Transporte Urbano / SITransporte) or MobiliseYourCity/AFD | Unknown | Request | C (best possible target) |
| **INEI-CEPAL (2024), *Migración interna y movilidad para estudiar y trabajar en cinco áreas metropolitanas, 2007 y 2017*** + Excel annex | Census 2017 commuting **for work** (employed aged 14+) **and study** (3-12, 13-18, 19+) per district: balance, balance per 100 residents, % retained. From these, residents and workplace/school totals per district (section 2.2) | District (21 districts of the city of Arequipa) | Census 2017 | Report: <https://www.inei.gob.pe/media/MenuRecursivo/publicaciones_digitales/Est/Lib1968/Libro.pdf> (129 MB). Annex: <https://cdn.www.gob.pe/uploads/document/file/6740536/5846499-anexos.xlsx> | Public INEI publication; no licence text checked, cite it | **Done** (section 2.2) | A (district level), C |
| INEI Census 2017 microdata / REDATAM | The full **district-to-district** commuting tables (work, study), not just their margins. The census captures only district of residence and of work/study (INEI-CEPAL 2024, p.5) | District | 2017 | REDATAM web: <https://censos2017.inei.gob.pe/redatam/> (responds; the user guide does not list the variables, so it is unverified whether the work/study district can be cross-tabulated online) | Public | Manual (a few hours) | C (strongest public target) |
| INEI Censos Nacionales 2025 | District population 2025 (INEI says Arequipa department ~1.815 million; press reports Cerro Colorado ~262 thousand) | District | 2025 | District results published July 2026 according to the press. The INEI news page on gob.pe returned **HTTP 418** to the fetch tool, so not retrieved: <https://www.gob.pe/institucion/inei/noticias/1420177-censos-nacionales-2025-poblacion-total-de-arequipa-alcanza-1-millon-815-mil-habitantes> | Public | Manual (minutes) | P (2025 update) |
| 2007 household O-D survey (ALG/TMB/INYPSA) and its updates (TARYET 2013; SNIP 77545 feasibility study, TransCAD model) | Household O-D survey of 4,100 households (also "4,000"), 184 zones, trip purposes, daily trips per person; an O-D matrix used in the BRT studies | 184 zones | Dec 2007 | Described in MPA, *Actualización del Plan Regulador de Rutas* (2015), printed p.3 and pp.10-11: <https://www.muniarequipa.gob.pe/descargas/transportes/plan_regulador_2015.pdf>. The survey itself is not public: request MPA / SITransporte | Unknown | Request | P (trip rates by purpose), C (old) |
| PDM 2025-2045 and PAT 2025-2045 (IMPLA) | Mobility diagnosis; possibly O-D or "zonas de transporte" annexes | Unknown | 2025-2026 | **Not found.** impla.gob.pe serves a bare directory index instead of a site. The press reports the final PDM was due July 2026 and IMPLA committed to publish it on 2026-11-06 (Congress note, not verified that it happened). No Google Drive folder was found by search | Unknown | Manual | Unknown |
| **MINEDU ESCALE, Padrón de instituciones educativas 2025** | Every school with **enrolment (`TALUM`)** and coordinates (`NLAT_IE`, `NLONG_IE`) (verified in the 2025 dictionary, `PADRON.DBF`) | Point | 2025 | Dictionary: <https://escale.minedu.gob.pe/documents/inicio/Bases%20de%20datos/A.%20Censo%20Educativo/2025/00_Diccionario%20marco%20censal%202025.pdf>; files from ESCALE "Padrón de IIEE" (<https://escale.minedu.gob.pe/web/inicio/padron-de-iiee>) | Public; licence not stated | Manual download (~1 h incl. processing) | A (education), C |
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

Two things stand out, and they shape the method (section 3.1):
- **The PMUS "generated" figures are AM-peak origins, not trips produced by residents.**
  The district of Arequipa originates 373 PT trips/h per 1,000 residents, against 96 for
  the city. Many of its 7 a.m. origins are therefore not homes: transfers, trip chains,
  or people who start elsewhere than at home.
- Sachaca (16 per 1,000) and Uchumayo (3 per 1,000) are implausibly low next to similar
  peripheral districts (43-82). This is probably an artefact of the PMUS zoning or of
  which district its zones were mapped to. It is an open question (section 4).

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

## 3. Proposed method

The standard aggregate approach is trip generation, then distribution with a doubly
constrained gravity model, i.e. Wilson's entropy-maximising model (Wilson, 1967; 1970;
Ortúzar & Willumsen, 2011, ch. 4-5). It runs on the 125 coarse zones, with costs from
`graph_coarse.json`. There are no mode-choice or assignment steps: the matrix is
**public-transport demand**, because the PMUS targets are PT trips.

### 3.1 Productions

**Recommended: district PT origins from the PMUS, shared inside each district.**
- The PMUS gives, for each district, the PT trips generated in the AM peak (2.1). These are the best available district totals, and they are already PT-only and peak-hour.
- Inside a district they are shared among its coarse zones. The population of each (coarse zone, district) pair comes from the census blocks, so district totals are exact.
- Sharing by population alone treats every origin as a home. That is wrong for the centre: the district of Arequipa originates 4x the city rate per resident. Two options:
  1. **Population only** (implemented; default). Simple, and exact at district level. It misplaces only non-home origins inside a district.
  2. **Population plus activity** (to add). Within district d, zone weight = (1 − h_d) × population share + h_d × activity share, where h_d is the non-home share of origins. Estimate h_d from the excess of the district's origin rate over the rate of residential districts. For example, h ≈ 1 − 96/373 ≈ 0.74 for Arequipa, h ≈ 0 for the periphery. Use the same activity proxies as attractions.
- Districts without a PMUS value (Chiguata) take the mean rate per resident of the others (implemented and reported).

**Alternative without PMUS totals:** population × trip rate. The only Arequipa rate the
sources support is the PMUS aggregate, 98,010 / 1,030,492 = **0.095 PT trips per resident
in the AM peak hour**. A daily matrix would need a daily rate or a peak-hour factor, and
no source found gives either for Arequipa (section 4).

**Updating 2017 to 2025.** The blocks are census 2017. With the census 2025 district
totals (section 4), every block of district d is scaled by Pop2025_d / Pop2017_d
(`DISTRICT_POPULATION`). The PMUS targets are 2017 values. For a 2025 matrix, scale each
district's PMUS target by the same growth, or the city total by the PMUS projection (+9.5%
to 2024). Then re-balance. Keep the 2017 matrix as the calibrated base year: it is the only
one with matching observations.

### 3.2 Attractions

**Recommended: district PT destinations from the PMUS, shared inside each district by a
weighted mix of proxies.**

A_j = Σ_d T_d × m_{j,d} / m_d, where m_{j,d} = Σ_k w_k × s_{k,j,d}:
- T_d is the district's PMUS PT attraction;
- s_{k,j,d} is the share of proxy k's city total located in zone j and district d;
- the w_k are weights summing to 1.

Proxies:

| Proxy k | Source now | Better source (section 4) | Why |
|---|---|---|---|
| population | census 2017 blocks | census 2025 | home-based return trips, local services |
| education | OSM `amenity=school/kindergarten` (count) | ESCALE enrolment `TALUM` | school trips dominate the morning peak (census: 334,351 students vs 466,945 employed) |
| higher_education | OSM `university/college` (count) | SUNEDU / ESCALE enrolment | large single attractors |
| health | OSM hospital/clinic/doctors/dentist | RENIPRESS with category | |
| markets | OSM marketplace, mall, supermarket | municipal market list | informal commerce is under-mapped |
| offices | OSM `office=*`, bank, town hall, courthouse | CENEC 2022 district jobs (request) | |
| shops | OSM `shop=*` | CENEC 2022 | |
| food | OSM restaurant/fast food/cafe (downloaded, weight 0 by default) | | |
| industrial_ha | OSM `landuse=industrial`, hectares | CENEC 2022 | Parque Industrial, Cerro Verde |
| commercial_ha | OSM `landuse=commercial/retail`, hectares | | |

A separate "city centre" term is not needed. The district totals already concentrate 29%
of PT attraction in the district of Arequipa, and its POI density places that inside the
district.

**Setting the weights.** At district level the PMUS totals fix the attractions, so the
weights only decide the distribution *inside* districts. No public data observes that
directly, so:
1. **Start** with judgement weights reflecting the AM-peak purpose mix: work and study dominate. The census gives 467k employed and 334k students. The women respondents of the PMUS perception survey give work as their main purpose, 52% (printed p.72). The defaults in `od/od.env` are such a first guess.
2. **Calibrate at district level against the census.** Without the PMUS targets (`ATTRACTION_TARGETS` empty), choose the w_k so the district attraction shares best match the INEI workers-by-workplace and students-by-school-district shares (2.2), by least squares on the 19 shares. Then the weights rest on census evidence, and keeping them when the PMUS totals are imposed carries that evidence inside the districts. This needs the ESCALE and (ideally) CENEC data to be meaningful. With OSM counts alone it is a weak fit.
3. **Vary them** in the ensemble (3.6), since they remain the least observed part.

### 3.3 Deterrence and cost

f(c_ij) = exp(−β c_ij), with c_ij in minutes:
- c_ij = bus in-vehicle time between the zone medoids. This is the shortest path on `graph_coarse.json`, whose times are calibrated to the PMUS 7.3 km/h commercial speed, so they include stops, as the PMUS M-10 time does.
- Optionally, + walking access at both ends (`ACCESS_TIME=flat|tobler`, from each zone's mean block-to-stop walk). This term is separable, exp(−β(w_i + w_j)) = exp(−β w_i) exp(−β w_j), so for a given β the row and column factors absorb it. It changes the matrix only through the calibrated β, because the mean trip cost then includes access, and through the diagonal. Zone-pair-specific access (block-weighted walks to the boarding stop actually used) would matter; zone means do not.
- Waiting time is not modelled: the PMUS gives only 38 − 34 = 4 min mean waiting, and a constant is absorbed in the same way.

The exponential form is the one derived from entropy maximisation with a total-cost
constraint (Wilson, 1970). The calibration condition is then that the model's mean trip
cost equals the observed mean (Hyman, 1969; Ortúzar & Willumsen, 2011, §5.5).

**Calibrating β.** Choose β so the matrix's mean trip cost equals the PMUS mean:
- **34 min** (M-10, on board and stops) for in-vehicle cost;
- **38 min** (M-9) if waiting is added;
- as a cross-check, 3.4 km (M-8), which is 28 min at 7.3 km/h.

The mean cost decreases monotonically with β in the doubly constrained model, so
`gravity.calibrate_beta` finds it by bisection. Each step is a full Furness balancing. The
PMUS mean is over all PT trips, intrazonal ones included, so the model mean is taken over
all cells too.

**Compared with the placeholder** β = ln 2 / median time:
- That rule makes the deterrence halve at the median trip time. It is a scale choice with no observation behind it.
- It also uses the *median of the cost between zone pairs*, not of the trips, so it depends on the zoning rather than on behaviour.
- Calibrated β reproduces an observed statistic of Arequipa's trips. The script prints both, and the calibrated value goes into the output.

**Risk.** One statistic (the mean) fixes one parameter, and the PMUS gives no trip-time
distribution to check the shape against. Validation (3.5) and the ensemble (3.6) cover
this.

### 3.4 Balancing, intrazonal trips, period

- **Balancing.** Doubly constrained: rows sum to productions, columns to attractions. Attractions are first scaled to the production total; the PMUS sums differ by 0.05%. Furness / iterative proportional fitting (Furness, 1965), which converges for a positive seed (Evans, 1970), stops at a relative error of 1e-9. Implemented in `gravity.furness`.
- **Intrazonal trips: keep them in the balancing.**
  - The PMUS totals include PT trips that start and end in the same coarse zone. The coarse zones are large: ~8,000 people on average, and fine zones up to 52 min by bus from their coarse medoid ([coarse_zoning.md](coarse_zoning.md)).
  - Dropping the diagonal before balancing would push those trips onto other zone pairs and inflate inter-zonal demand.
  - So the diagonal stays in the balancing. Its cost is half the bus time to the nearest zone, a common heuristic, plus access. The diagonal is reported.
  - The optimizer zeroes it anyway (`TransitNetwork.__init__`), which is right: it cannot serve trips inside a node.
  - The diagonal share is sensitive to `INTRAZONAL_FACTOR`, so that factor belongs in the ensemble. `INTRAZONAL=drop` is available for comparison.
- **Period: AM peak hour (06:45-07:45), not daily.** Every Arequipa target (totals, district P/A, mean time, desire lines, corridor loads) is for the AM peak. The peak is also when the network is dimensioned. A daily matrix would need a peak-hour factor that no source gives. Directional asymmetry (inbound to the centre in the morning) is real and kept: the matrix is not symmetrised. The optimizer symmetrises only for route generation (`sym_demand`).

### 3.5 Calibration targets and validation

**Reproduced by construction** (checked by the script, not evidence of fit):

| Target | Source | Tolerance |
|---|---|---|
| District PT productions and attractions, AM peak | PMUS Fig. 40/41 | Furness error < 1e-9 |
| Total PT trips | PMUS 98,010/h (transcribed sums 97,845 / 97,796) | report the gap |
| Mean PT trip time (in-vehicle + stops) | PMUS M-10, 34 min | bisection, < 0.01 min |

**Independent validation** (not used in calibration; this is what tells whether the matrix is plausible):

| Check | Source | Suggested acceptance |
|---|---|---|
| Arequipa ↔ Cerro Colorado, Alto Selva Alegre, Paucarpata, JLByR: above 2,500 trips/h **in each direction** | PMUS printed p.55 | all 8 flows ≥ 2,500 (or within 20%, given transcription and zoning differences) |
| Eastern sub-sector flows (Arequipa, Miraflores, Mariano Melgar, Paucarpata, JLByR) among the strongest short flows | PMUS printed p.55 | qualitative |
| Share of trips staying within their district, by district | INEI 2017 work and study retention (2.2) | the same ranking: Spearman ρ ≥ 0.6 across districts. Levels differ by definition: PT peak trips vs all commuters by any mode, and walking trips are mostly intra-district and missing from PT |
| Share of attraction in the district of Arequipa | INEI: 23.1% of jobs, 28.5% of school places; PMUS 29% of PT attraction | consistent by construction with PMUS. The inside-district spread should put the historic centre zone(s) highest |
| Corridor loads | PMUS Table 8 | after assigning the matrix to today's routes (`routes_existing_coarse_final.json`) in the optimizer's evaluation: corridor ranking and order of magnitude (within ±30%) |
| Trip length | PMUS M-8, 3.4 km | mean straight-line or network distance of the matrix (to add) |
| If obtained: district-to-district census commuting (REDATAM) or the PMUS model matrix | section 4 | district-level correlation (R² of flows), coincidence ratio of trip-time distributions (Ortúzar & Willumsen, 2011, §5.5) |

The script prints the first three checks now: the desire lines, and the within-district
shares next to the INEI work retention.

### 3.6 Robustness: an ensemble of matrices

The matrix is an estimate, so thesis results should not depend on one guess (Zhao &
Kockelman, 2002, show how such uncertainty propagates through demand models). Plan:
- β: the values calibrated to 28, 34 and 38 min (the three PMUS-consistent targets of 3.3). `ENSEMBLE_BETA_FACTORS` gives factors of the main β meanwhile.
- Attraction weights: N = 10 Dirichlet draws centred on the calibrated weights (`ENSEMBLE_WEIGHT_DRAWS`, `ENSEMBLE_CONCENTRATION`, seeded, so reproducible).
- Productions: population-only vs population + activity (3.1), once the second is implemented.
- Intrazonal factor: 0.5 and 1.0.

Run the optimizer on the central matrix and on every member. Report how the Pareto front
and the chosen networks change: hypervolume range, route overlap with the central
solution. Claims in the thesis should hold across the ensemble.

## 4. Open questions and data to get manually

**Data to get (in order of value):**
1. **District-to-district commuting from census 2017 (REDATAM).** In <https://censos2017.inei.gob.pe/redatam/>, look for the person variables on the district where the person works and where the person studies. Cross them with the district of residence for the province of Arequipa, and export to Excel. This gives the real district O-D for mandatory trips (all modes, all day): the strongest public check on β and on the attraction weights. If the web tool does not expose the variables, ask INEI (the INEI-CEPAL report was built from them).
2. **The PMUS model matrices / ITS** (2017 base year, 2021 survey). Ask IMPLA or MPA (SITransporte) for the technical support reports, the zoning (Figure 34) and the calibrated PT matrix of the AM peak. If they are shared, they replace most of this estimate as a calibration target.
3. **Census 2025 district populations** (INEI; the gob.pe page blocked the fetch). Make a CSV with columns `ubigeo,population` for the 19 districts, and set `DISTRICT_POPULATION`.
4. **ESCALE padrón 2025** (`PADRON.DBF`: `TALUM`, `NLAT_IE`, `NLONG_IE`, also `NIVEL_MOD`): enrolment by school, to replace OSM school counts.
5. **CENEC 2022 employment by district** (INEI request): replaces OSM offices/shops/industrial as the jobs proxy.
6. **PDM / PAT 2025-2045 (IMPLA).** If they are now published, look for "matriz origen-destino", "encuesta domiciliaria", "zonas de transporte", "generación y atracción de viajes", "reparto modal", and the mobility diagnosis volume and its annexes.
7. The 2007 ALG household survey report (trip rates by purpose, daily trips per person) and the SNIP 77545 feasibility study (ask MPA). These are the only sources for daily rates and purposes.
8. Optional: higher-education enrolment by campus (SUNEDU), RENIPRESS with coordinates, the UNSA southern-cone thesis, the Lima JICA 2012 generation models.

**Open questions:**
- PMUS digits: check the four doubtful labels (Cayma, Tiabaya, Yura ×2), ideally in the original figures (ask for the image files or the model).
- Sachaca (16 per 1,000) and Uchumayo (3 per 1,000) PT origin rates are far below similar districts. Are those PMUS zones mapped to other districts, or is PT really that rare there? Using them as hard targets would starve those coarse zones.
- Non-home origins in central districts (3.1, option 2): implement before calibrating the weights.
- Mean-time target: 34 min (M-10) against the graph's in-vehicle times, or 28 min from the 3.4 km mean at 7.3 km/h? The two PMUS figures imply different speeds (6.0 vs 7.3 km/h). Both go in the ensemble until the PMUS model clarifies it.
- Medoid-to-medoid times understate the time of short inter-zonal trips and overstate some others. Should the cost use block-weighted times between zones (`walk_links_coarse.json` has these for neighbours only)?
- External trips: the PMUS model has 8 external entries, and the ~200 trips/h gap between the transcribed sums and 98,010 may be those. They are ignored here.
- Is the AM peak hour the right matrix for the optimizer, or a peak period (e.g. 06:00-09:00)? This needs a factor (data item 7).

## 5. Code

```
python od/build_od.py [settings.env]       # default od/od.env
```

| File | Contents |
|---|---|
| `od/build_od.py` | Loads the coarse layer, shares productions and attractions, computes costs, balances, calibrates β, prints the checks, writes the outputs and the ensemble |
| `od/gravity.py` | Furness balancing, β calibration (bisection to a target mean cost), weighted median, cost histogram |
| `od/pois.py` | OSM POI download (OSMnx `features_from_bbox`), categories (`CATEGORY_RULES`), aggregation to (coarse zone, district) by nearest census block |
| `od/od.env` | Settings, each documented. Unknown keys and bad values stop the run |
| `od/targets/` | The PMUS and INEI district tables (section 2), with a README of sources |
| `data/osm_pois.json` | POI cache (downloaded 2026-12-14, 430 KB), committed so runs are reproducible. Deleting it downloads again (~1.5 min) |

**Outputs** (in `OUTPUT_DIR`, the repo root by default):
- `od_<OD_NAME>.json`, with these fields:
  - `status` and `provisional`;
  - `units`;
  - `zones`: coarse zone ids, the same order as the matrix rows and columns, matching `zones_coarse.json`;
  - `zone_district`;
  - `settings`, including β, its rule and the placeholder β for comparison, and the POI download date;
  - `productions`, `attractions`;
  - `checks`: totals, Furness error, mean and median cost, intrazonal and intra-district shares, cost histogram, district P/A against the targets, PMUS desire lines, and within-district share against INEI retention;
  - `poi_report`;
  - `matrix`: n × n, trips, 4 decimals.
- `od_<OD_NAME>_demand.txt`: the same matrix as whitespace-separated rows. It is the format of the optimizer's `read_matrix`, verified to load as 125 × 125.
- `od_<OD_NAME>_mNN.json` / `_demand.txt`: the ensemble members, each recording its β factor, weight set and seed.

**Determinism.** There are no clocks or random calls except the seeded ensemble draws.
Zones and (zone, district) pairs are processed in sorted order, and values are rounded
before writing. Three runs with the same inputs wrote byte-identical files (SHA-1
checked). The POI download depends on the day's OSM data. That is why it is cached and its
date is recorded in the output.

**Current state.** The committed settings build `od_provisional_pmus_osm`:
- PMUS district productions and attractions;
- OSM-based attraction weights (first guesses);
- β calibrated to 34 min;
- intrazonal trips kept.

It is **provisional** and not committed as an input for the optimizer. Before setting
`PROVISIONAL=false`:
1. Settle the open questions on the PMUS digits and on Sachaca/Uchumayo.
2. Implement option 2 of 3.1.
3. Replace the school and jobs proxies (items 4-5).
4. Calibrate the weights against the INEI district shares (3.2).
5. Pass the validation checks of 3.5.

## 6. References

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
