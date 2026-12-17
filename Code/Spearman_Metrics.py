#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Nov 23 14:18:11 2026

@author: bipul
"""

import pandas as pd
from scipy.stats import spearmanr

df = pd.read_excel("community_outcomes.xlsx")

L = df["Total_links"].values
D = df["Diversity"].values
B = df["Total_biomass"].values
S = df["Stability"].values
T = df["Mean_trophic_level"].values

DB = spearmanr(D,B)
DL = spearmanr(D,L)
DS = spearmanr(D,S)
DT = spearmanr(D,T)
BL = spearmanr(B,L)
BS = spearmanr(B,S)
BT = spearmanr(B,T)
LS = spearmanr(L,S)
LT = spearmanr(L,T)
ST = spearmanr(S,T)

print("Richness-Biomass = ", DB[0])
print("Richness-Link density = ", DL[0])
print("Richness-Stability = ", DS[0])
print("Richness-Mean trophic level = ", DT[0])
print("Biomass-Link density = ", BL[0])
print("Biomass-Stability = ", BS[0])
print("Biomass-Mean trophic level = ", BT[0])
print("Link density-Stability= ", LS[0])
print("Link density- Mean trophic level = ", LT[0])
print("Stability-Mean trophic level = ", ST[0])
