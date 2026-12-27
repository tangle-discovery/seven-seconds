"""Writes hd_rows.json: Harmonic Drive component sets copied from the published catalogue tables (kind: published, page numbers in SRC).
Efficiency is read off a chart (measured from the chart, +-0.02), not printed as a number."""
import json, pathlib
DE = "https://harmonicdrive.de/fileadmin/Downloads/Produkte/Kataloge/Harmonic_Drive_Gears_EN_1053522.pdf"
US = "https://web.archive.org/web/20240624140624id_/https://www.harmonicdrive.net/_hd/content/documents/CSD_Component.pdf"
SRC = {"CSG": f"{DE} p.32 Table 1.1.4 (ratings, mass), p.37 Table 1.1.6 (size), p.38 Table 1.1.11 (stiffness)",
       "CPL": f"{DE} p.54 Table 1.2.3, p.55 Table 1.2.4, p.56 Table 1.2.6",
       "CSD": f"{DE} p.68 Table 1.3.3, p.69 Table 1.3.4, p.70 Table 1.3.6; ratcheting {US} p.67 Table 067-3"}
# size: od, length, bore, mass g, J kgm2, max rpm grease, average rpm grease
geo = {"CSG": {14: (50, 28.6, 11, 90, .033e-4, 8500, 3500), 17: (60, 32.6, 10, 150, .079e-4, 7300, 3500), 20: (70, 33.6, 16, 280, .193e-4, 6500, 3500), 25: (85, 37.1, 20, 420, .413e-4, 5600, 3500)},
       "CPL": {14: (50, 18.1, 13.5, 55, .02e-4, 8500, 3500), 17: (60, 20.4, 18, 100, .049e-4, 7300, 3500), 20: (70, 21.9, 21, 140, .112e-4, 6500, 3500)},
       "CSD": {14: (50, 11.0, 11, 60, .021e-4, 8500, 3500), 17: (60, 12.5, 15, 100, .054e-4, 7300, 3500), 20: (70, 14.0, 20, 130, .090e-4, 6500, 3500), 25: (85, 17.0, 24, 240, .282e-4, 5600, 3500)}}
# (series, size, ratio): repeated peak, average, rated, momentary
rat = {("CSG",14,50):(23,9,7,46),("CSG",14,80):(30,14,10,61),("CSG",14,100):(36,14,10,70),("CSG",17,50):(44,34,21,91),("CSG",17,80):(56,35,29,113),("CSG",17,100):(70,51,31,143),("CSG",17,120):(70,51,31,112),
       ("CSG",20,50):(73,44,33,127),("CSG",20,80):(96,61,44,165),("CSG",20,100):(107,64,52,191),("CSG",20,120):(113,64,52,191),("CSG",20,160):(120,64,52,191),
       ("CSG",25,50):(127,72,51,242),("CSG",25,80):(178,113,82,332),("CSG",25,100):(204,140,87,369),
       ("CPL",14,50):(18,6.9,5.4,35),("CPL",14,80):(23,11,7.8,47),("CPL",14,100):(28,11,7.8,54),("CPL",17,50):(34,26,16,70),("CPL",17,80):(43,27,22,87),("CPL",17,100):(54,39,24,87),
       ("CPL",20,30):(27,20,15,50),("CPL",20,50):(56,34,25,98),("CPL",20,80):(74,47,34,127),("CPL",20,100):(82,49,40,134),("CPL",20,120):(87,49,40,134),
       ("CSD",14,50):(12,4.8,3.7,24),("CSD",14,100):(19,7.7,5.4,31),("CSD",17,50):(23,18,11,48),("CSD",17,80):(29,19,15,55),("CSD",17,100):(37,27,16,55),
       ("CSD",20,50):(39,24,17,69),("CSD",20,80):(51,33,24,76),("CSD",20,100):(57,34,28,76),("CSD",20,160):(64,34,28,76),("CSD",25,50):(69,38,27,127),("CSD",25,80):(96,60,44,152),("CSD",25,100):(110,75,47,152)}
K2 = {"CSG": {14: (4.7e3, 6.1e3), 17: (11e3, 14e3), 20: (18e3, 25e3), 25: (34e3, 50e3)}, "CPL": {14: (4.7e3, 6.1e3), 17: (11e3, 14e3), 20: (18e3, 25e3)}, "CSD": {14: (3.7e3, 4.4e3), 17: (8.8e3, 9.4e3), 20: (13e3, 17e3), 25: (27e3, 37e3)}}
ratch = {("CSD",14,50):60,("CSD",14,100):55,("CSD",17,50):105,("CSD",17,80):140,("CSD",17,100):110,("CSD",20,50):150,("CSD",20,80):245,("CSD",20,100):180,("CSD",25,50):315,("CSD",25,80):475,("CSD",25,100):350}
rows = []
for (s, z, i), (tr, ta, tn, tm) in rat.items():
    od, L, bore, m, J, nmax, nav = geo[s][z]
    r = dict(model=f"{s}-{z}-{i}-2A", ratio=i, od_mm=od, length_mm=L, bore_mm=bore, mass_g=m, J_kgm2=J, repeated_Nm=tr, average_Nm=ta, rated_Nm=tn, momentary_Nm=tm, max_input_rpm=nmax, average_input_rpm=nav,
             K2_Nm_per_rad=K2[s][z][0 if i == 50 else 1], eta=0.74 if i >= 80 else 0.75, eta_note="measured from chart 070-2/070-5 of the CSD catalogue at rated torque, 2000 rpm, 40 C, +-0.02; used for all three series (assumed)", kind="published", source=SRC[s])
    if (s, z, i) in ratch: r["ratchet_Nm"] = ratch[s, z, i]
    rows.append(r)
json.dump(dict(_about=__doc__, rows=rows), open(pathlib.Path(__file__).with_name("hd_rows.json"), "w"), indent=1)
print(len(rows), "rows")
