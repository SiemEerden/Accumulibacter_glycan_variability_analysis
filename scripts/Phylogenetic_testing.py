# -*- coding: utf-8 -*-
"""
Created on Tue Sep 24 12:37:27 2024

@author: saeerden
"""

import BioInfFunctions as BFnc
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os
import seaborn as sns

outputdata = "../outputs"

KOs = list(pd.read_excel(f"{outputdata}/KOMAP.xlsx", index_col=0).columns)
genomes = list(pd.read_excel(f"{outputdata}/KOMAP.xlsx", index_col=0).index)

phylodataset = pd.DataFrame(None,columns=["prev","MPU","maxcladefrac","cladesizelist"])

n = 0
for KO in KOs:
    
    print(f"{n+1} of {len(KOs)}")
    n+=1
    if not os.path.isfile(f"{outputdata}/intermediate_files/ACCsequences/{KO}.fna") or not os.path.isfile(f"{outputdata}/intermediate_files/KEGGsequences/{KO}.fna"):
        print(f"skipping {KO}: no sequence file\n")
        continue
    combinedfasta = ""
    with open(f"{outputdata}/intermediate_files/ACCsequences/{KO}.fna","r") as file:
        combinedfasta += file.read()
        n_acc  = combinedfasta.count(">G")
        if n_acc <= 5:
            print(f"skipping {KO}: too few detected sequences\n")
            continue
        
    with open(f"{outputdata}/intermediate_files/KEGGsequences/{KO}.fna","r") as file:
        combinedfasta += file.read()
    with open(f"{outputdata}/intermediate_files/{KO}_combinedset.fna","w") as file:
        file.write(combinedfasta.replace(":", "_"))
    
    #Construct tree of gene family
    tree = BFnc.makePhyloTree(f"{outputdata}/intermediate_files/{KO}_combinedset.fna", f"{outputdata}/intermediate_files")
    
    #Remove the KEGG accumulibacter if we happen to have sampled it
    pruneleaves = [leaf for leaf in tree.get_terminals() if leaf.name.startswith("app_")]
    for pruneleaf in pruneleaves:
        tree.prune(pruneleaf)

    #Make two list of all Accumulibacter and non-Accumulibacter leaves
    acc_leaves = [leaf for leaf in tree.get_terminals() if leaf.name.startswith("GCA_")]
    other_leaves = [leaf for leaf in tree.get_terminals() if not leaf.name.startswith("GCA_")]
    
    prev = len(acc_leaves)/len(genomes)
    
    #Get list of all children of LCA of Accumulibacter
    LCA_Acc = tree.common_ancestor(acc_leaves)
    LCA_children = LCA_Acc.get_terminals()
    if len(LCA_children) == len(tree.get_terminals()):  #Set confidence to one if the LCA is the root of the tree
        LCA_Acc.confidence = 1
    
    
    if LCA_Acc.confidence < 0.8:                #Is the LCA of Accumulibacter well-supported? (no = undecided)
        MPU = "U"
    elif len(LCA_children) > len(acc_leaves):   #Are are children of the Accumulibacter LCA also Accumulibacter? (yes = polyphyletic, no = monophyletic)
        MPU = "P"
    else:
        MPU = "M"
    
    
    #Find all monophyletic clades
    monophyl_clades = []
    for clade in tree.find_clades():
        cladeleaves = {leaf for leaf in clade.get_terminals()}
        if set(acc_leaves).issuperset(cladeleaves):
            monophyl_clades.append((clade,clade.get_terminals()))
        
    #Remove all monophyletic clades that are subclades of other monophyletic clades
    monophyl_clades.sort(key=lambda clade: len(clade[1]), reverse=True)
    i = 0 
    while i < len(monophyl_clades)-1:
        clade1 = monophyl_clades[i]
        
        clades_to_remove = []
        for clade2 in monophyl_clades[i+1:]:
            if set(clade1[1]).issuperset(set(clade2[1])):
                clades_to_remove.append(clade2)
        monophyl_clades = [clade for clade in monophyl_clades if not clade in clades_to_remove]
        i+=1

    #Record data
    maxcladefrac = len(monophyl_clades[0][1])/len(acc_leaves)
    cladesizelist = [len(clade[1]) for clade in monophyl_clades]
    
    phylodataset.loc[KO] = [prev,MPU,maxcladefrac,cladesizelist]
    
    #Commandline readout:
    print(f"{KO} is {MPU} at prevalence {prev}")
    print(f"Percentage of leaves in largest clade: {maxcladefrac}")
    print(f"List of clade sizes:\n{cladesizelist}\n")

### Plots

# Make bar plot
categories = ["Accessory", "Core"]
monophyl = [len(phylodataset.query("prev >= 0.9 and MPU == 'M'")), len(phylodataset.query("prev < 0.9 and MPU == 'M'"))]
polyphyl = [len(phylodataset.query("prev >= 0.9 and MPU == 'P'")), len(phylodataset.query("prev < 0.9 and MPU == 'P'"))]
undec = [len(phylodataset.query("prev >= 0.9 and MPU == 'U'")), len(phylodataset.query("prev < 0.9 and MPU == 'U'"))]
# Bar positions
x = np.arange(len(categories))

phylodataset['Category'] = np.where(phylodataset['prev'] > 0.9, 'con', 'var')

# Create the violin plot
plt.figure(figsize=(5, 5))
sns.violinplot(x='Category', 
               y='maxcladefrac', 
               data=phylodataset[~phylodataset["MPU"].str.contains("U", na=False)], 
               inner=None, 
               alpha=0.4,
               color="#AED6F1",
               order=['con', 'var'], 
               linewidth=0)


# Add individual data points, colored by 'Z'
sns.stripplot(x='Category', 
              y='maxcladefrac', 
              data=phylodataset[~phylodataset["MPU"].str.contains("U", na=False)],
              color='black', 
              size=3, 
              jitter=True, 
              alpha=0.7, 
              order=['con', 'var'], 
              edgecolor='white', 
              linewidth=0.3)

plt.ylim(0, 1.02)

# Change axis labels
plt.xlabel("", fontsize=12)   # Change X-axis label
plt.ylabel("Monophyly", fontsize=12)   # Change Y-axis label

# Customize X-axis tick labels
plt.xticks(ticks=[0, 1], labels=["Core set", "Accessory set"], fontsize=10)  # Renaming categories

# Show the plot
plt.savefig(f"{outputdata}/monophyly_plot.png", dpi=300)

coredataset = phylodataset[phylodataset['Category'] == "con"]
coredataset = coredataset[~coredataset["MPU"].str.contains("U", na=False)]["maxcladefrac"]

accesorydataset = phylodataset[phylodataset['Category'] == "var"]
accesorydataset = accesorydataset[~accesorydataset["MPU"].str.contains("U", na=False)]["maxcladefrac"]

import scipy.stats as sps
def statistic(x,y):
    return np.median(x) - np.median(y)
n_perm = 100000
res = sps.permutation_test((coredataset, accesorydataset), statistic, n_resamples=n_perm)

#Make histogram of permutation test distribution
plt.figure()
plt.hist(res.null_distribution, bins=50)
plt.axvline(res.statistic, color='red', linestyle='dashed', linewidth=2, label='Observed Diff')
# Add vertical lines for the critical values
plt.axvline(np.percentile(res.null_distribution, 2.5), color='blue', linestyle='dashed', linewidth=2, label='95% interval')
plt.axvline(np.percentile(res.null_distribution, 97.5), color='blue', linestyle='dashed', linewidth=2)
plt.legend()
plt.savefig(f"{outputdata}/permutation_monophyly_histogram.png", dpi=300)
