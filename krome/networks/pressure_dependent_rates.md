# Pressure-dependent reactions: collected rate data (2026-11-30)

Effective two-body rate coefficients [cm3 s-1]. "ours now" = what KROME currently sums. Collection only: no network was changed.
* JPL = NASA/JPL Evaluation 20 (JPL Publication 25-1), air as M, k0(298/T)^n, broadening 0.6 (eq. 2.3).
* IUPAC = Atkinson et al., ACP 4, 1461 (2004) [I-x] and ACP 6, 3625 (2006) [II-x], N2/air, reaction-specific Fc. Newer IUPAC web sheets not checked.
* VULCAN = local VULCAN_ref/thermo files (most common entry), A T^B exp(-C/T), simple Lindemann. STAND = local Stand_2022Nov.txt, (T/300)^n exp(-C/T), Lindemann.
* No source here is for an H2-dominated bath gas; 880 K is outside most atmospheric fit ranges.

## H+O2 -> HO2

* network R72 (with M, low-pressure): `5.47E-32*(Tgas/298.)**(-1.80e+00)`
* network R73 (no M): `5.34E-11*(Tgas/298.)**(0.60e+00)*exp(122/Tgas)`
* JPL: k0 5.3e-32 n=1.8; kinf 9.5e-11 m=-0.4
* IUPAC I-14: k0 = 5.4e-32*(T/300)**-1.8; kinf = None; Fc = None; T 200-600 K
* VULCAN (11 files): 2.17e-29 -1.1 0 1.46e-13 1 224 | 2012TUR/NAG284-302 / 1996DUC/PET10367-10379 300-1850 / 298-6000
* STAND lines 49-50 (O2 H HO2): k0 4.11e-32 n=-1.10 C=0; kinf 7.51e-11 n=0.00 C=0

| condition | ours now | JPL | IUPAC | VULCAN | STAND |
|---|---|---|---|---|---|
| Earth surface 288 K | 8.1e-11 | 1.2e-12 | 1.5e-12 | 1e-12 | 1.1e-12 |
| stratosphere 220 K | 7.8e-11 | 1.7e-13 | 1.9e-13 | 1.1e-13 | 1.2e-13 |
| K2 layer 47 300 K | 8.1e-11 | 3.5e-13 | 3.9e-13 | 2.9e-13 | 3e-13 |
| K2 deep 880 K | 1.2e-10 | 2.6e-12 | 3.2e-12 | 4.9e-12 | 4.8e-12 |

## CH3+H -> CH4

* network R126 (no M): `3.5e-10`
* network R127 (with M, low-pressure): `6.01E-29*(Tgas/298.)**(-1.80)`
* VULCAN (17 files): 1.76e-24 -1.8 0 2.06e-10 -0.4 0 | 300-1000, 300-2500
* STAND lines 67-68 (H CH3 CH4): k0 8.9e-29 n=-1.80 C=318; kinf 3.2e-10 n=0.13 C=25.4

| condition | ours now | VULCAN | STAND |
|---|---|---|---|
| Earth surface 288 K | 1.9e-09 | 2.1e-11 | 2.1e-10 |
| stratosphere 220 K | 5.6e-10 | 2.1e-11 | 5.8e-11 |
| K2 layer 47 300 K | 7.8e-10 | 2e-11 | 1.3e-10 |
| K2 deep 880 K | 3.9e-09 | 1.4e-11 | 3.3e-10 |

## NO+O -> NO2

* network R151 (with M, low-pressure): `1.01E-31*((Tgas/298.)**-1.60)`
* network R152 (no M): `2.99E-11`
* JPL: k0 9.1e-32 n=1.5; kinf 3e-11 m=0
* IUPAC I-31: k0 = 1.0e-31*(T/300)**-1.6; kinf = 3.0e-11*(T/300)**0.3; Fc = 0.85; T 200-300 K
* VULCAN (14 files): 1.3e-23 -2.87 781 5.45e-12 0.3 0 | 1991TSA/HER609-663 / 1997ATK/BAU1329-1499 200-2500, 200-2500
* STAND lines 53-54 (NO O NO2): k0 9e-32 n=-1.50 C=0; kinf 3e-11 n=0.00 C=0

| condition | ours now | JPL | IUPAC | VULCAN | STAND |
|---|---|---|---|---|---|
| Earth surface 288 K | 3.3e-11 | 1.8e-12 | 2.3e-12 | 1.8e-12 | 2.2e-12 |
| stratosphere 220 K | 3e-11 | 2.6e-13 | 3.2e-13 | 1.4e-13 | 2.8e-13 |
| K2 layer 47 300 K | 3.1e-11 | 5.6e-13 | 6.9e-13 | 5.4e-13 | 6.4e-13 |
| K2 deep 880 K | 3.7e-11 | 4.1e-12 | 5.7e-12 | 6.6e-12 | 5.9e-12 |

## NO+OH -> HNO2

* network R155 (with M, low-pressure): `7.42E-31*((Tgas/298.)**-2.40)`
* network R156 (no M): `3.30E-11`
* JPL: k0 7.1e-31 n=2.6; kinf 3.6e-11 m=0.1
* IUPAC I-42: k0 = 7.4e-31*(T/300)**-2.4; kinf = 3.3e-11*(T/300)**-0.3; Fc = exp(-T/1420); T 200-400 K
* VULCAN (14 files): 1.4e-24 -2.51 -34 3.31e-12 -0.05 363 | 1991TSA/HER609-663 / 1991TSA/HER609-663 200-2500 / 200-2500
* STAND lines 105-106 (HO NO HNO2): k0 8.91e-31 n=-2.10 C=0; kinf 3.31e-11 n=-0.30 C=0

| condition | ours now | JPL | IUPAC | VULCAN | STAND |
|---|---|---|---|---|---|
| Earth surface 288 K | 5.3e-11 | 7.8e-12 | 1e-11 | 6.9e-13 | 1.4e-11 |
| stratosphere 220 K | 3.6e-11 | 2.3e-12 | 2.7e-12 | 4.4e-13 | 3.1e-12 |
| K2 layer 47 300 K | 3.8e-11 | 3.3e-12 | 4.1e-12 | 6.7e-13 | 5.4e-12 |
| K2 deep 880 K | 5.6e-11 | 7e-12 | 6.3e-12 | 1.5e-12 | 1.5e-11 |

## NO2+O -> NO3

* network R158 (with M, low-pressure): `9.02E-32*((Tgas/298.)**-2.00)`
* network R159 (no M): `2.30E-11*((Tgas/298.)**0.24)`
* JPL Table 2-2 (chemical activation, text extraction): association 3.4e-31 n=1.6, 2.3e-11 m=0.2; plus O+NO2->NO+O2 channel 5.3e-12 exp(200/T), which also depends on pressure
* IUPAC I-33: k0 = 1.3e-31*(T/300)**-1.5; kinf = 2.3e-11*(T/300)**0.24; Fc = 0.6; T 200-400 K
* VULCAN (3 files): 4.12e-20 -4.08 1240 2.19e-11 0 0 | 1991TSA/HER / 1991TSA/HER 200-2500, 200-400

| condition | ours now | IUPAC | VULCAN |
|---|---|---|---|
| Earth surface 288 K | 2.5e-11 | 2.2e-12 | 1.2e-12 |
| stratosphere 220 K | 2.2e-11 | 3.5e-13 | 8.1e-14 |
| K2 layer 47 300 K | 2.4e-11 | 7.6e-13 | 3.7e-13 |
| K2 deep 880 K | 3.4e-11 | 5.1e-12 | 3.4e-12 |

## NO2+OH -> HNO3

* network R160 (with M, low-pressure): `3.30E-30*((Tgas/298.)**-4.50)`
* network R161 (no M): `2.70E-11`
* JPL: k0 1.8e-30 n=3; kinf 2.8e-11 m=0
* IUPAC I-43: k0 = 3.3e-30*(T/300)**-3.0; kinf = 4.1e-11; Fc = 0.4; T 200-300 (k0), 200-400 K
* VULCAN (3 files): 4.49e-19 -4.5 0 2.7e-11 0 0 | 2012TRO6387-6393 / 2012TRO6387-6393 300-430, 220-430
* STAND lines 115-116 (NO2 HO HNO3): k0 1.8e-30 n=3.00 C=0; kinf 2.8e-11 n=0.00 C=0

| condition | ours now | JPL | IUPAC | VULCAN | STAND |
|---|---|---|---|---|---|
| Earth surface 288 K | 1.2e-10 | 1.1e-11 | 1.2e-11 | 2.1e-11 | 1.6e-11 |
| stratosphere 220 K | 5.3e-11 | 4.5e-12 | 5.2e-12 | 1.3e-11 | 1.4e-12 |
| K2 layer 47 300 K | 5e-11 | 5.6e-12 | 6.3e-12 | 1.3e-11 | 8.9e-12 |
| K2 deep 880 K | 3.7e-11 | 8.5e-12 | 9.4e-12 | 7.5e-12 | 2.8e-11 |

## HO2+NO2 -> HNO4

* network R165 (with M, low-pressure): `1.80E-31*((Tgas/298.)**-3.20)`
* network R166 (no M): `4.70E-12`
* JPL: k0 1.9e-31 n=3.4; kinf 4e-12 m=0.3
* IUPAC I-46: k0 = 1.8e-31*(T/300)**-3.2; kinf = 4.7e-12; Fc = 0.6; T 220-360 K

| condition | ours now | JPL | IUPAC |
|---|---|---|---|
| Earth surface 288 K | 9.7e-12 | 1.4e-12 | 1.5e-12 |
| stratosphere 220 K | 5.7e-12 | 5.9e-13 | 5.6e-13 |
| K2 layer 47 300 K | 6e-12 | 6.7e-13 | 6.9e-13 |
| K2 deep 880 K | 7e-12 | 7.1e-13 | 9.8e-13 |

## NO2+NO3 -> N2O5

* network R176 (no M): `1.90E-12*((Tgas/298.)**0.20)`
* network R177 (with M, low-pressure): `2.81E-30*((Tgas/298.)**-3.50)`
* JPL: k0 2.4e-30 n=3; kinf 1.6e-12 m=-0.1
* IUPAC I-61: k0 = 3.6e-30*(T/300)**-4.1; kinf = 1.9e-12*(T/300)**0.2; Fc = 0.35; T 200-300 (k0), 200-400 K
* VULCAN (4 files): 1.28e-21 -3.5 0 6.43e-13 0.2 0 | 1997ATK/BAU1329-1499 / 1997ATK/BAU1329-1499 200-400, 200-500

| condition | ours now | JPL | IUPAC | VULCAN |
|---|---|---|---|---|
| Earth surface 288 K | 8.1e-11 | 1.4e-12 | 1.3e-12 | 1.9e-12 |
| stratosphere 220 K | 1.8e-11 | 1e-12 | 9.2e-13 | 1.7e-12 |
| K2 layer 47 300 K | 2.2e-11 | 1.1e-12 | 9.7e-13 | 1.8e-12 |
| K2 deep 880 K | 2.8e-11 | 1.4e-12 | 1e-12 | 2.3e-12 |

## OH+SO2 -> HSO3

* network R191 (no M): `1.31e-12*(Tgas/298.)**(-0.70e-00)`
* network R192 (with M, low-pressure): `3.01E-31*(Tgas/298.)**(-3.30e-00)`
* JPL: k0 2.9e-31 n=4.1; kinf 1.7e-12 m=-0.2
* IUPAC I-86: k0 = 4.5e-31*(T/300)**-3.9; kinf = 1.3e-12*(T/300)**-0.7; Fc = 0.525; T 200-300 K
* VULCAN (2 files): 5.85e-23 -3.3 0 7.07e-11 -0.7 0 | 1997ATK/BAU1329-1499
* STAND lines 447-448 (SO2 HO HSO3): k0 1.1e-30 n=-4.30 C=0; kinf 1.6e-12 n=0.00 C=0

| condition | ours now | JPL | IUPAC | VULCAN | STAND |
|---|---|---|---|---|---|
| Earth surface 288 K | 9.8e-12 | 9.9e-13 | 8.5e-13 | 1.2e-12 | 1.5e-12 |
| stratosphere 220 K | 3.3e-12 | 5.4e-13 | 5.7e-13 | 9.3e-13 | 1.3e-12 |
| K2 layer 47 300 K | 3.5e-12 | 5.6e-13 | 5.3e-13 | 9e-13 | 1.3e-12 |
| K2 deep 880 K | 4.1e-12 | 5.1e-13 | 3.1e-13 | 5.4e-13 | 1.2e-12 |

## O+O -> O2

* network R85 (with M, low-pressure): `5.21e-35*exp(900./Tgas)`
* VULCAN (17 files): 5.21e-35 0 -900 | 1986TSA/HAM1087
* STAND lines 19-20 (O O O2): k0 1.67e-33 n=-1.00 C=0; kinf 1.21e-11 n=-2.00 C=0

| condition | ours now | VULCAN | STAND |
|---|---|---|---|
| Earth surface 288 K | 3e-14 | 3e-14 | 4.3e-14 |
| stratosphere 220 K | 6.2e-15 | 6.2e-15 | 4.6e-15 |
| K2 layer 47 300 K | 7.6e-15 | 7.6e-15 | 1.2e-14 |
| K2 deep 880 K | 5.9e-14 | 5.9e-14 | 2e-13 |

## O+O2 -> O3

* network R86 (with M, low-pressure): `5.70E-34*(Tgas/298.)**(-2.60e+00)`
* JPL: k0 6.1e-34 n=2.4; no kinf (low-pressure limit only)
* IUPAC I-1: k0 = 5.6e-34*(T/300)**-2.6; kinf = None; Fc = None; T 100-300 K
* VULCAN (3 files): 5.09e-27 -2.8 0 2.81e-12 0 0 | 1997ATK/BAU1329-1499 / 1989ATK/BAU881-1097 200-300, 200-300
* STAND lines 21-22 (O2 O O3): k0 6e-34 n=-2.40 C=0; kinf 2.81e-12 n=0.00 C=0

| condition | ours now | JPL | IUPAC | VULCAN | STAND |
|---|---|---|---|---|---|
| Earth surface 288 K | 1.6e-14 | 1.7e-14 | 1.6e-14 | 1.6e-14 | 1.6e-14 |
| stratosphere 220 K | 2.5e-15 | 2.5e-15 | 2.5e-15 | 2.8e-15 | 2.5e-15 |
| K2 layer 47 300 K | 4.1e-15 | 4.4e-15 | 4.1e-15 | 4.3e-15 | 4.4e-15 |
| K2 deep 880 K | 1.4e-14 | 1.9e-14 | 1.4e-14 | 1.2e-14 | 1.8e-14 |

## OH+OH -> H2O2

* network R89 (with M, low-pressure): `6.94E-31*((Tgas/298.)**-0.80)`
* JPL: k0 6.9e-31 n=1; kinf 2.6e-11 m=0
* IUPAC I-22: k0 = 6.9e-31*(T/300)**-0.8; kinf = 2.6e-11; Fc = 0.50; T 200-400 K
* VULCAN (11 files): 1.6e-23 -3 0 1.51e-11 -0.37 0 | 1986TSA/HAM1087 / 1992BAU/COB411-429 500-2500 / 200-1500
* STAND lines 103-104 (HO HO H2O2): k0 1.01e-30 n=-4.30 C=340; kinf 2.61e-11 n=0.00 C=0

| condition | ours now | JPL | IUPAC | VULCAN | STAND |
|---|---|---|---|---|---|
| Earth surface 288 K | 1.8e-11 | 6.4e-12 | 5.4e-12 | 1.7e-12 | 6.8e-12 |
| stratosphere 220 K | 1.8e-12 | 1.4e-12 | 1.2e-12 | 1.2e-12 | 1.5e-12 |
| K2 layer 47 300 K | 5e-12 | 3e-12 | 2.6e-12 | 1.3e-12 | 2.2e-12 |
| K2 deep 880 K | 1.2e-10 | 1.4e-11 | 1.3e-11 | 1.1e-12 | 2.5e-12 |

## CO+O -> CO2

* network R91 (with M, low-pressure): `1.70E-33*exp(-1515/Tgas)`
* VULCAN (16 files): 1.7e-33 0 1510 2.66e-14 0 1459 | 300-2500, ??
* STAND lines 41-42 (CO O CO2): k0 1.2e-32 n=0.00 C=2.16e+03; kinf 1e-14 n=0.00 C=1.63e+03

| condition | ours now | VULCAN | STAND |
|---|---|---|---|
| Earth surface 288 K | 2.2e-16 | 9.6e-17 | 2.9e-17 |
| stratosphere 220 K | 3.5e-18 | 3.2e-18 | 1.1e-18 |
| K2 layer 47 300 K | 8e-17 | 5.8e-17 | 2.6e-17 |
| K2 deep 880 K | 1.2e-13 | 4.9e-15 | 1.6e-15 |

## CO+H -> HCO

* network R92 (with M, low-pressure): `5.29E-34*exp(370./Tgas)`
* VULCAN (16 files): 5.29e-34 0 370 1.96e-13 0 1369 | 300-2500, ??
* STAND lines 37-38 (H CO CHO): k0 1.4e-34 n=0.00 C=100; kinf 1.96e-13 n=0.00 C=1.37e+03

| condition | ours now | VULCAN | STAND |
|---|---|---|---|
| Earth surface 288 K | 4.8e-14 | 1.2e-15 | 1e-15 |
| stratosphere 220 K | 5.7e-15 | 1.3e-16 | 1.2e-16 |
| K2 layer 47 300 K | 1.3e-14 | 7.3e-16 | 5.4e-16 |
| K2 deep 880 K | 3.3e-13 | 3.2e-14 | 2.3e-14 |

## H+H -> H2

* network R101 (with M, low-pressure): `6.03e-33*((Tgas/298.)**-1.00)*exp(27./Tgas)`
* VULCAN (17 files): 2.7e-31 -0.6 0 3.31e-06 -1 0 | 100-5000, ??
* STAND lines 9-10 (H H H2): k0 9.13e-33 n=-0.60 C=0; kinf 1e-11 n=0.00 C=0

| condition | ours now | VULCAN | STAND |
|---|---|---|---|
| Earth surface 288 K | 1.7e-13 | 2.3e-13 | 2.3e-13 |
| stratosphere 220 K | 1.8e-14 | 2.1e-14 | 2.2e-14 |
| K2 layer 47 300 K | 4.8e-14 | 6.4e-14 | 6.6e-14 |
| K2 deep 880 K | 8.6e-13 | 1.9e-12 | 1.6e-12 |

## H+OH -> H2O

* network R104 (with M, low-pressure): `3.26E-30*((Tgas/298.)**-3.06)*exp(-796./Tgas)`
* VULCAN (13 files): 3.89e-25 -2 0 4.26e-11 0.23 -57.5 | 300-3000, 300-3000
* STAND lines 45-46 (HO H H2O): k0 6.78e-31 n=-2.00 C=0; kinf 2.09e-10 n=0.00 C=0

| condition | ours now | VULCAN | STAND |
|---|---|---|---|
| Earth surface 288 K | 5.7e-12 | 7.3e-11 | 1.7e-11 |
| stratosphere 220 K | 4.4e-13 | 1.5e-11 | 2.5e-12 |
| K2 layer 47 300 K | 1.6e-12 | 2.7e-11 | 4.8e-12 |
| K2 deep 880 K | 2e-11 | 1.1e-10 | 2.8e-11 |

## CH3+O2 -> CH3O2

* network R109 (with M, low-pressure): `4.49E-31*((Tgas/298.)**-3.00)`
* JPL: k0 4.1e-31 n=3.6; kinf 1.2e-12 m=-1.1
* IUPAC II-86: k0 = 1.0e-30*(T/300)**-3.3; kinf = 1.8e-12*(T/300)**1.1; Fc = 0.27; T 200-300 K
* VULCAN (3 files): 4.49e-31 -3 0 1.21e-12 1.2 0 | 1997DEM/SAN1-266 / 1992BAU/COB411-429 200-300 / 300-800
* STAND lines 261-262 (CH3 O2 CH3O2): k0 7.14e-31 n=-3.00 C=0; kinf 2.19e-12 n=0.90 C=0

| condition | ours now | JPL | IUPAC | VULCAN | STAND |
|---|---|---|---|---|---|
| Earth surface 288 K | 1.2e-11 | 8.1e-13 | 7.5e-13 | 4.7e-19 | 1.9e-12 |
| stratosphere 220 K | 2.2e-12 | 4.2e-13 | 3.5e-13 | 8.4e-20 | 1.1e-12 |
| K2 layer 47 300 K | 3.2e-12 | 5.5e-13 | 4.7e-13 | 1.2e-19 | 1.5e-12 |
| K2 deep 880 K | 7.1e-12 | 1.1e-12 | 1.1e-12 | 2.7e-19 | 3.9e-12 |

## O+SO -> SO2

* network R189 (with M, low-pressure): `4.82e-31*(Tgas/298.)**(-2.17e-00)`
* VULCAN (7 files): 1.13e-25 -2.17 0 5.31e-11 0 0 | 2003LU/WU11020-11029 / 1988SIN/CVE1377 298-3000 / 298
* STAND lines 445-446 (SO O SO2): k0 4.82e-31 n=-2.17 C=0; kinf 3.5e-11 n=0.00 C=0

| condition | ours now | VULCAN | STAND |
|---|---|---|---|
| Earth surface 288 K | 1.3e-11 | 1e-11 | 9.6e-12 |
| stratosphere 220 K | 1.9e-12 | 1.8e-12 | 1.8e-12 |
| K2 layer 47 300 K | 3.5e-12 | 3.3e-12 | 3.2e-12 |
| K2 deep 880 K | 1.9e-11 | 1.4e-11 | 1.2e-11 |

## O+SO2 -> SO3

* network R193 (with M, low-pressure): `4.00E-32*exp(-1000/Tgas)`
* JPL: k0 1.8e-33 n=-2; kinf 4.1e-14 m=-1.8
* IUPAC I-77: k0 = 4.0e-32*exp(-1000/T); kinf = None; Fc = None; T 200-400 K
* VULCAN (1 files): 4e-32 0 1000 6.1e-13 0 850 | 1997ATK/BAU1329-1499 / 2005NAI/GOU1219-1225 200-400 / 290-840
* STAND lines 439-440 (SO2 O SO3): k0 1.32e-31 n=0.00 C=1e+03; kinf 5e-12 n=0.00 C=0

| condition | ours now | JPL | IUPAC | VULCAN | STAND |
|---|---|---|---|---|---|
| Earth surface 288 K | 3.1e-14 | 1.2e-14 | 3.1e-14 | 1.6e-14 | 1e-13 |
| stratosphere 220 K | 8.5e-16 | 1.4e-15 | 8.5e-16 | 8e-16 | 2.8e-15 |
| K2 layer 47 300 K | 1e-14 | 6.7e-15 | 1e-14 | 8.1e-15 | 3.4e-14 |
| K2 deep 880 K | 5.3e-12 | 2.3e-13 | 5.3e-12 | 2.2e-13 | 3.9e-12 |

## N2+O_1D -> N2O

* network R56 (no M): `3.5E-37*(Tgas/298.)**(-0.60e+00)`
* JPL: k0 2.8e-36 n=0.9; no kinf (low-pressure limit only)
* IUPAC I-35: k0 = 2.8e-36; kinf = None; Fc = None; T 298 K
* STAND lines 391-392 (O_1D N2 N2O): k0 2.8e-36 n=-0.90 C=0; kinf 6.76e-17 n=-1.90 C=0

| condition | ours now | JPL | IUPAC | STAND |
|---|---|---|---|---|
| Earth surface 288 K | 3.6e-37 | 7.2e-17 | 7e-17 | 3.6e-17 |
| stratosphere 220 K | 4.2e-37 | 7.4e-18 | 5.6e-18 | 7e-18 |
| K2 layer 47 300 K | 3.5e-37 | 2e-17 | 2e-17 | 1.6e-17 |
| K2 deep 880 K | 1.8e-37 | 4.3e-16 | 1.1e-15 | 8.6e-18 |

## H+H2CO -> CH2OH

* network R99 (no M): `2.41e-13*((Tgas/298.)**-1.40)*exp(-7720./Tgas)`
* **No data found in the four sources for this product.**

| condition | ours now |
|---|---|
| Earth surface 288 K | 5.8e-25 |
| stratosphere 220 K | 2.1e-28 |
| K2 layer 47 300 K | 1.6e-24 |
| K2 deep 880 K | 8.2e-18 |

## H+H2CO -> CH3O

* network R100 (no M): `3.99e-11*exp(-2069./Tgas)`
* STAND lines 113-114 (CH2O H CH3O): k0 1.8e-31 n=0.66 C=863; kinf 4.34e-12 n=1.66 C=863

| condition | ours now | STAND |
|---|---|---|
| Earth surface 288 K | 3e-14 | 1.1e-13 |
| stratosphere 220 K | 3.3e-15 | 5.2e-15 |
| K2 layer 47 300 K | 4e-14 | 5.7e-14 |
| K2 deep 880 K | 3.8e-12 | 8.3e-12 |

## CH3+OH -> CH3OH

* network R111 (no M): `1.00E-10`
* VULCAN (1 files): 2.1e-27 0 0 1.3e-10 0 0 
* STAND lines 229-230 (HO CH3 CH3OH): k0 6.4e-29 n=0.00 C=1.03e+03; kinf 6.33e-11 n=0.10 C=0

| condition | ours now | VULCAN | STAND |
|---|---|---|---|
| Earth surface 288 K | 1e-10 | 1.3e-10 | 2.6e-11 |
| stratosphere 220 K | 1e-10 | 1.3e-10 | 1.2e-12 |
| K2 layer 47 300 K | 1e-10 | 1.3e-10 | 1.2e-11 |
| K2 deep 880 K | 1e-10 | 1.3e-10 | 7e-11 |

## CH3+O -> CH3O

* network R118 (no M): `7.51E-14*((Tgas/298.)**-2.12)*exp(-314./Tgas)`
* **No data found in the four sources for this product.**

| condition | ours now |
|---|---|
| Earth surface 288 K | 2.7e-14 |
| stratosphere 220 K | 3.4e-14 |
| K2 layer 47 300 K | 2.6e-14 |
| K2 deep 880 K | 5.3e-15 |

## H2O+SO3 -> H2SO4

* network R194 (no M): `1.20E-15`
* **No data found in the four sources for this product.**

| condition | ours now |
|---|---|
| Earth surface 288 K | 1.2e-15 |
| stratosphere 220 K | 1.2e-15 |
| K2 layer 47 300 K | 1.2e-15 |
| K2 deep 880 K | 1.2e-15 |

## H+SO -> HSO

* network R226 (no M): `5.34E-11*(Tgas/298.)**(0.60e+00)*exp(122/Tgas)`
* **No data found in the four sources for this product.**

| condition | ours now |
|---|---|
| Earth surface 288 K | 8e-11 |
| stratosphere 220 K | 7.7e-11 |
| K2 layer 47 300 K | 8.1e-11 |
| K2 deep 880 K | 1.2e-10 |

## CH3SCH3+OH -> CH3SOHCH3

* network R403 (no M): `3.02e-31*(Tgas/298.)**(-6.24)`
* JPL note I11: k0 = 3.0e-31 (298/T)^6.24 is only the reversible ADDITION step; the net reaction also needs the equilibrium constant and the adduct + O2 rate
* IUPAC I-94 (240-360 K): abstraction 1.13e-11 exp(-253/T); addition, effective: 1.0e-39 [O2] exp(5820/T) / (1 + 5.0e-30 [O2] exp(6280/T)), so it needs O2
* **No data found in the four sources for this product.**

| condition | ours now |
|---|---|
| Earth surface 288 K | 3.7e-31 |
| stratosphere 220 K | 2e-30 |
| K2 layer 47 300 K | 2.9e-31 |
| K2 deep 880 K | 3.5e-34 |

## Measured breakdown rates with both limits (IUPAC), effective first-order [s-1]

* HNO4 breakdown, IUPAC I-47: k0 = 4.1e-5*exp(-10650/T) [per M]; kinf = 4.8e15*exp(-11170/T); Fc = 0.6; T 260-300 K
* N2O5 breakdown, IUPAC I-62: k0 = 1.3e-3*(T/300)**-3.5*exp(-11000/T) [per M]; kinf = 9.7e14*(T/300)**0.1*exp(-11080/T); Fc = 0.35; T 200-400 (k0), 200-300 K
