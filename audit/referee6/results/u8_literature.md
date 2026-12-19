# U8 literature and specification checks (2026-12-19, arXiv API via Firecrawl; full text of Mowlavi+2026 read from arXiv PDF)

| Reference | Verified bibliographic data | Content (from abstract) | Decision |
|---|---|---|---|
| Corsaro et al. 2017 | A&A 605, A3; doi:10.1051/0004-6361/201731094; arXiv:1707.07474 | Metallicity affects granulation of red giants in three open clusters (Kepler, APOGEE) | Cite where metallicity-dependent convection/granulation is mentioned (Sect. 6) |
| Ardern-Arentsen et al. 2025 | MNRAS 537, 1984; doi:10.1093/mnras/staf096; arXiv:2410.11077 | Neural-network [Fe/H] and [C/Fe] from XP for 10 million stars; C-rich stars at all metallicities | Cite with the carbon-star and XP-metallicity caveats |
| Kushwahaa et al. 2026 | arXiv:2611.26701, accepted MNRAS (no volume yet) | ML classification of Galactic C-rich (4,227) and O-rich (304,090) AGB candidates from Gaia DR3 | Cite in the carbon-star paragraph (independent C-star identification) |
| Jönsson et al. 2020 | AJ 160, 120; doi:10.3847/1538-3881/aba592 (arXiv:2007.05537) | APOGEE DR16 analysis; improved coolest giants | bib entry correct; DOI added |
| Mészáros et al. 2020 | MNRAS 492, 1641; doi:10.1093/mnras/stz3496 (arXiv:1912.04839) | BACCHUS GC abundances, 31 clusters | correct; DOI added |
| McDonald & Trabucchi 2019 | MNRAS 484, 4678; doi:10.1093/mnras/stz324 (arXiv:1901.06325) | AGB wind onset at B->C' transition, contemporaneous with LSP onset | correct; DOI added |
| Zhang, Green & Rix 2023 | MNRAS 524, 1855; doi:10.1093/mnras/stad1941 (arXiv:2303.03420) | XP parameters for 220 million stars | correct; DOI added |

DR4 LPV specification (Mowlavi et al. 2026, arXiv:2612.06074, Sect. 2 and abstract):
- least-squares periodogram 0.00034-0.03 d^-1 (33-2941 d), step 1.7e-5 d^-1, Baluev FAP; >=20 epochs in G, G_RP, G_BP;
  photometric periods kept only if detected in two bands; first period >35 d. Matches the paper's description.
- Baseline "about 2000 d" (the paper's 66 months = 2008 d is consistent).
- Selection "with no amplitude condition" (colour, G S/N, number of epochs).
- "For the small-amplitude variables ... Gaia frequently returning the LSP where OGLE lists a shorter one"; OSARGs with
  true periods <35 d appear as aliases. Directly relevant to U3 (bulge: DR4 labels 1,624 OGLE short-period-dominant stars,
  median OGLE P1 = 50 d, as LSP-dominant).
