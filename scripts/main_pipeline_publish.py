# -*- coding: utf-8 -*-
"""
Created on Mon Sep 23 14:18:51 2024

@author: saeerden
"""
#%% Preamble: libraries and pre-definitions

import os
import tarfile
import subprocess
import numpy as np
import pandas as pd
import scipy.stats as sps
import BioInfFunctions as BFnc
import Bio.SeqIO as BpySeq
import Bio.Phylo as BpyPhy
import time
import seaborn as sns
import json
import matplotlib.pyplot as plt

core_cutoff = 0.9
pathway_completeness_threshold = 0.75

genomesrc = "../genomes"
HMMsrc = "../hmmerprofiles"
outputdata = "../outputs"

os.makedirs(f"{outputdata}", exist_ok=True)
os.makedirs(f"{outputdata}/intermediate_files", exist_ok=True)

#Get HQ genomes
with open(f"{genomesrc}/HQ_MAGS.txt","r") as file:
    genomes = file.read().split("\n")

#Read list of relevant KOFAM entries
KOlist = []
with open(f"{HMMsrc}/KEGGquery.txt","r") as file:
    for line in file:
        KOlist.append(line.split(" ")[0])
        
#Generate naming list for genomes
accession_to_name = pd.read_excel(f"{genomesrc}/checkm_output.xlsx")
accession_to_name = dict(zip(accession_to_name["Genome Accession Number"], accession_to_name["Species Name"]))
for genome in accession_to_name.keys():
    accession_to_name[genome] += f" {genome}"
    accession_to_name[genome] = accession_to_name[genome].replace("Candidatus Accumulibacter", "Ca. Acc.")


#%% Prepare HMMer profile database

# #Extract the relevant HMMs from the archive
# print("Extracting HMM database, please stand by")
# with tarfile.open(f"{HMMsrc}/KOFAM/kofam_profiles.tar.gz", 'r:gz') as tar:
#     for member in tar.getmembers():
#         if os.path.basename(member.name)[:-4] in (KOlist+["K00937"]):
#             print(f"Extracting {member.name}")
#             tar.extract(member,path=f"{inputdata}/profiles")

     
# # Put PPK1 profile in project input directory
# subprocess.call(f"wsl mv \"{inputdata}/profiles/profiles/K00937.hmm\" \"{inputdata}/profiles/KOFAM_PPK1.hmm\"", shell=True)

# # Concatenate NT-sugar HMMer profiles to single file to speed up search routine 
# subprocess.call("wsl cat ../Input\ data/profiles/profiles/*.hmm > ../Input\ data/profiles/KOFAM_NTsugars.hmm")
# subprocess.call("wsl rm -rf directory_name ../Input\ data/profiles/profiles/")

# Write file of number of training sequences per profile (for confidence) 


# Retrieve reporting thresholds
thresholds = {}
#Read and parse HMMer threshold file into directory
with open(f"{HMMsrc}/KOFAM_thresholds.txt","r") as file:
    for line in file:
        threshold_data = line.strip().split("\t")
        thresholds[threshold_data[0]] = [threshold_data[1], threshold_data[2]]




#%% Search genomes for PPK1, construct tree, prune false accumulibacters

fasta = ""
dbpath = f"{HMMsrc}/KOFAM_PPK1.hmm"

#Loop through genomes and retrieve PPK1 gene sequences
for genome in (genomes+["CP000089.1"]): #We add outgroup: Dechloromonas aromatica
    print(genome)
    
    #HMMer search for PPK1 on genome using KEGG KO K00937
    AApath = f"{genomesrc}/genomes_ORFs/{genome}_AA.faa"
    # if genome == "CP000089.1":
    #     AApath = f"{outgroupsrc}/genomes_ORFs/CP000089.1_AA.faa"
    
    out = BFnc.runHMMer(AApath, dbpath, thresholds, SingleCopyBest = True)
    
    #Report if genome does not contain PPK1
    if out == {}:
        print("PPK1 not found")
        continue
    
    #Retrieve nucleotide sequences of found PPK1 genes
    fna = BpySeq.parse(f"{genomesrc}/genomes_ORFs/{genome}_NA.fna","fasta")
    # if genome == "CP000089.1":
    #     fna = BpySeq.parse(f"{outgroupsrc}/genomes_ORFs/CP000089.1_NA.fna","fasta")
    # else:
    #     fna = BpySeq.parse(f"{genomesrc}/genomes_ORFs/{genome}_NA.fna","fasta")
    
    for record in fna:
        if record.id == list(out)[0]:
            if "X" in record.seq or "N" in record.seq:
                print("Bad PPK1 sequence (contains ambiguous bases)")
                break
            print("Retrieving sequence")
            fasta += f">{genome}\n"
            fasta += f"{record.seq[:-1]}\n"
            break

#Combine all PPK1 sequences in new fasta file

PPK1fna = f"{outputdata}/intermediate_files/PPK1_genes_Accumulibacter.fna"
with open(f"{outputdata}/intermediate_files/PPK1_genes_Accumulibacter.fna","w") as file:
    file.write(fasta)

#Construct tree, root at outgroup
PPK1tree = BFnc.makePhyloTree(PPK1fna, f"{outputdata}/intermediate_files")
outgroup = ["CP000089.1"]
PPK1tree.root_with_outgroup(outgroup)
PPK1tree.ladderize()

#Remove all genomes that do not descend from C1/C2 ancestor
CI_acc = [key for key, value in accession_to_name.items() if "regalis" in value][0]
CII_acc = [key for key, value in accession_to_name.items() if "similis" in value][0]

leaves = [leaf for leaf in PPK1tree.get_terminals()]
for leaf in leaves:
    if leaf.name in outgroup:
        root = leaf
        continue
    if leaf.name == CI_acc:
        C1leaf  = leaf    
    if leaf.name == CII_acc:
        C2leaf = leaf
        
common_clade = PPK1tree.common_ancestor(C1leaf, C2leaf)    
all_leaves = PPK1tree.get_terminals()
clade_leaves = common_clade.get_terminals()+[root]
leaves_to_prune = [leaf for leaf in all_leaves if leaf not in clade_leaves]
for leaf in leaves_to_prune:
    PPK1tree.prune(leaf)

#Write pruned tree to newick file, store genome accessions
BpyPhy.write(PPK1tree,f"{outputdata}/intermediate_files/PPK1tree_curated.nwk","newick")
genomes = [leaf.name for leaf in PPK1tree.get_terminals() if leaf.name.startswith("GCA")]


# %% Use HMMER for glycan pathway genes and put presence/absence in dataframe


print("\nSearching for glycan precursors")

#Initialize locus tag matrix
loci = pd.DataFrame(index=genomes+outgroup, columns=KOlist, dtype=object)
loci.loc[:, :] = [[[] for _ in range(len(loci.columns))] for _ in range(len(loci.index))]

dbpath = f"{HMMsrc}/KOFAM_NTsugars.hmm"
beforehmmer = time.time()

#Run HMMer on each genome
for i, genome in enumerate(genomes):
    print(f"searching genome {i+1} of {len(genomes)}: {genome}")
    
    # if genome in outgroup:
        # AApath = f"{outgroupsrc}/genomes_ORFs/CP000089.1_AA.faa"
    # else:
    AApath = f"{genomesrc}/genomes_ORFs/{genome}_AA.faa"
        
    out = BFnc.runHMMer(AApath, dbpath, thresholds, SingleCopyBest = True)
    
    #Report found locus tags in matrix
    for locus in out:
        for profile in out[locus]:
            if not profile in KOlist:
                continue
            loci.loc[genome,profile]+=[locus]
            
            
    afterhmmer = time.time()
    timeleft = ((afterhmmer-beforehmmer)/(i+1))*(len(genomes)-(i+1))
    print(f"Estimated time left: {int(timeleft // 3600):02}:{int((timeleft % 3600) // 60):02}:{int(timeleft % 60):02}")

#Remove gene families that were never detected
def is_column_empty_list(column):
    return all(elem == [] for elem in column)    
loci = loci.loc[:, ~loci.apply(is_column_empty_list, axis=0)]

#Make fasta files of ORFs per KO
KOlist_hits = loci.columns
sequencerecords = [ [] for KO in KOlist_hits]
for genome in genomes:
    # if genome in outgroup:
        # fna = BpySeq.parse(f"{outgroupsrc}/genomes_ORFs/CP000089.1_NA.fna","fasta")
    # else:
    fna = BpySeq.parse(f"{genomesrc}/genomes_ORFs/{genome}_NA.fna","fasta")
    
    seqs = {entry.id:entry for entry in fna}
    for i, KO in enumerate(KOlist_hits):
        for j, locus in enumerate(loci.loc[genome,KO]):
            seq_to_add = seqs[locus]
            seq_to_add.description = ""
            seq_to_add.id = f"{genome}_{KO}_{j}"
            sequencerecords[i].append(seq_to_add)
            
for i, KO in enumerate(KOlist_hits):
    with open(f"{outputdata}/intermediate_files/ACCsequences/{KO}.fna","w") as file:
        BpySeq.write(sequencerecords[i], file, "fasta")

#Make presence/absence dataframe
KO_heatmap = loci.copy().map(lambda x: 0 if x == [] else 1)
KO_heatmap = KO_heatmap.drop(outgroup)
KO_heatmap_clustered = sns.clustermap(KO_heatmap, metric="hamming", method="single", row_cluster=False, cmap="coolwarm")
KO_heatmap_clustered.data2d.to_excel(f"{outputdata}/KOMAP.xlsx")

#%% Load KO heatmap (to avoid running HMMer if not necessary) and load analysis input data

KO_heatmap = pd.read_excel(f"{outputdata}/KOMAP.xlsx", index_col=0)
genomes = list(KO_heatmap.index)

prev_data = pd.read_excel("../other_data/monomer_rareness_srivastava.xlsx", index_col=1)
prev_data = prev_data[["Monomer", "Percentage"]]
prev_data["Percentage"] = prev_data["Percentage"] / 100
prev_data = prev_data.rename(columns={'Percentage': 'Prev_GA', 'Monomer':'Name'})
prev_data["Prev_HMMer"] = 0

#%% Convert gene presence/absence matrix to whole pathway presence/absence matrix

Pathway_heatmap = pd.DataFrame(0, index=genomes, columns=prev_data.index)

#Check for sufficiently complete pathway to target
for cpd in prev_data.index:
    with open(f"../other_data/pathway_modules/{cpd}_modules.json", 'r') as file:
        KOsets = json.load(file)   
    for genome in Pathway_heatmap.index:
        KO_detected = list(KO_heatmap.loc[genome,KO_heatmap.loc[genome,:]==1].index)
        for path in KOsets:
            completeness = sum(1 for step in path if step in KO_detected)/len(path)
            term_enz = path[-1] in KO_detected
            
            #Pathway is complete if more than x% is found + terminal enzyme
            if completeness > pathway_completeness_threshold and term_enz:
                Pathway_heatmap.loc[genome,cpd] = 1
                break
            Pathway_heatmap.loc[genome,cpd] = 0
    
    #Report measured pathway prevalence to analysis data
    prev_data.loc[cpd,"Prev_HMMer"] = Pathway_heatmap[cpd].sum()/len(genomes)

#Change column index to legible names
Pathway_heatmap.rename(columns=prev_data["Name"], inplace=True)
            
#Filter out pathways absent in Accumulibacter
prev_data_f = prev_data[prev_data["Prev_HMMer"] != 0]
prev_data_f = prev_data[prev_data["Prev_GA"] != 0]


#%% Plot pathway abundance in Accumulibacter vs overall prevalence 

#Plot the figure of abundance in dataset vs general abundance
plt.figure()
plt.scatter(100*prev_data_f["Prev_HMMer"],100*prev_data_f["Prev_GA"], s=10)
plt.xlim((0,100))
plt.xlabel("Prevalence in Accumulibacter (%)")
plt.ylim((0,100))
plt.ylabel("Prevalence in bacterial kingdom (%)")
plt.axvspan(core_cutoff*100, 100, facecolor='lightgreen', alpha=0.5)
plt.savefig(f"{outputdata}/prevalence_plot.png", dpi=300, bbox_inches='tight')


#%% Perform permutation test to test significance of core/shell separation
core_prevs = prev_data_f[prev_data_f['Prev_HMMer'] >= core_cutoff]["Prev_GA"].values
acc_prevs = prev_data_f[prev_data_f['Prev_HMMer'] < core_cutoff]["Prev_GA"].values

def statistic(x,y):
    return np.median(x) - np.median(y)

n_perm = 100000
res = sps.permutation_test((core_prevs, acc_prevs), statistic, n_resamples=n_perm)

    
pval = res.pvalue
print("------------------------------------------------------")
print(f"Core cut-off = {100*core_cutoff:.2f}%")
print(f"'Commonness' in core group: Median = {100*np.median(core_prevs):.2f}%, Interquartile range = {100*np.percentile(core_prevs, 25):.2f}% - {100*np.percentile(core_prevs, 75):.2f}%")
print(f"'Commonness' in accessory group: Median = {100*np.median(acc_prevs):.2f}%, Interquartile range = {100*np.percentile(acc_prevs, 25):.2f}% - {100*np.percentile(acc_prevs, 75):.2f}%")
print(f"Significance of difference by permutation test (n={n_perm}): p-value = {pval}")

#Make histogram of permutation test distribution
plt.figure()
plt.hist(res.null_distribution, bins=50)
plt.axvline(res.statistic, color='red', linestyle='dashed', linewidth=2, label='Observed Diff')
# Add vertical lines for the critical values
plt.axvline(np.percentile(res.null_distribution, 2.5), color='blue', linestyle='dashed', linewidth=2, label='95% interval')
plt.axvline(np.percentile(res.null_distribution, 97.5), color='blue', linestyle='dashed', linewidth=2)
plt.legend()
plt.savefig(f"{outputdata}/Permutation_histogram.png", dpi=300, bbox_inches='tight')

#%% Plot cluster heatmap next to PPK1 tree

#Prepare datasets
Pathway_heatmap_core = Pathway_heatmap.loc[:, (Pathway_heatmap.mean()>=core_cutoff)]
Pathway_heatmap_accessory = Pathway_heatmap.loc[:, ((Pathway_heatmap.mean()<core_cutoff) & (Pathway_heatmap.mean()>0.05))]

# Reindex the DataFrame to rearrange the columns to similar patterns
Pathway_heatmap_core = Pathway_heatmap_core[Pathway_heatmap_core.sum().sort_values(ascending=False).index]
Pathway_heatmap_accessory = sns.clustermap(Pathway_heatmap_accessory, metric="hamming", method="single", row_cluster=False, cmap="coolwarm").data2d

# Set widths for plots
cols1 = Pathway_heatmap_core.shape[1]
cols2 = Pathway_heatmap_accessory.shape[1]

column_width = 0.2  # Arbitrary unit, you can adjust this for your needs

width1 = cols1 * column_width
width2 = cols2 * column_width
# width3 = cols3 * column_width

# Set up the figure with the calculated widths
fig, (axt, ax1, ax2) = plt.subplots(
    1, 3, figsize=(3+width1 + width2, 10), 
    gridspec_kw={'width_ratios': [1,width1, width2], 'wspace': 0.05},
    dpi=100
)

# Plot the heatmaps
sns.heatmap(Pathway_heatmap_core, ax=ax1, cbar=False, cmap="coolwarm", yticklabels=False, linewidths = .9)
sns.heatmap(Pathway_heatmap_accessory, ax=ax2, cbar=False, cmap="coolwarm", yticklabels=False, linewidths = .9)

# Remove the axis titles
ax1.set_xlabel("")
ax2.set_xlabel("")

# Set the titles for each subplot
ax1.set_title("Core set", fontsize=12, fontweight='bold')
ax2.set_title("Accessory set", fontsize=12, fontweight='bold')

# Adjust x-tick label size and force all labels to display
for ax, data in zip([ax1, ax2], [Pathway_heatmap_core, Pathway_heatmap_accessory]):
    # Set the x-tick positions to be at the center of each column
    ax.set_xticks(np.arange(data.shape[1]) + 0.5)  # Shift the ticks to center
    ax.set_xticklabels(data.columns, rotation=45, ha='right', fontsize=10)  # Set x-tick labels


# Plot the phylogenetic tree directly in axt
axt.axis('off')  # Hide the axes for the tree subplot

tree = BpyPhy.read(f"{outputdata}/intermediate_files/PPK1tree_curated.nwk", "newick")

for genome in tree.get_terminals():
    if genome.name in outgroup:
        tree.prune(genome)
    else:
        genome.name = ""    

# matplotlib.rc('font', size=6)
tree.root.branch_length = 0
BpyPhy.draw(tree, do_show=False, axes=axt, branch_labels=False, show_confidence=False)
axt.set_xlim(axt.get_xlim()[0], axt.get_xlim()[1]*0.85)
# axt.set_ylim(ax1.get_ylim())

plt.subplots_adjust(bottom=0.3)
pos = ax1.get_position()
ax1.set_position([pos.x0 - 0.02, pos.y0, pos.width, pos.height])
pos = ax2.get_position()
ax2.set_position([pos.x0 - 0.02, pos.y0, pos.width, pos.height])

# Save the figure with higher resolution
plt.savefig(f"{outputdata}/heatmap.png", dpi=300)  # Save with specified DPI

# # Display the plot
# plt.show()

#%% State changes
tree = BpyPhy.read(f"{outputdata}/intermediate_files/PPK1tree_curated.nwk", "newick")

for genome in tree.get_terminals():
    if genome.name in outgroup:
        tree.prune(genome)
    else:
        pass

statechanges_core = BFnc.FitchParsimony(tree, Pathway_heatmap_core)
statechanges_core = pd.DataFrame(statechanges_core, index=Pathway_heatmap_core.columns)

statechanges_accessory = BFnc.FitchParsimony(tree, Pathway_heatmap_accessory)
statechanges_accessory = pd.DataFrame(statechanges_accessory, index=Pathway_heatmap_accessory.columns)


def statistic(x,y):
    return np.median(x) - np.median(y)
n_perm = 100000
res = sps.permutation_test((statechanges_core, statechanges_accessory), statistic, n_resamples=n_perm)
pval = res.pvalue
print("")
print(f"Gain/loss events in core group: Median = {np.median(statechanges_core):.1f}, Interquartile range = {np.percentile(statechanges_core, 25):.1f} - {np.percentile(statechanges_core, 75):.1f}")
print(f"Gain/loss events in accessory group: Median = {np.median(statechanges_accessory):.1f}, Interquartile range = {np.percentile(statechanges_accessory, 25):.1f} - {np.percentile(statechanges_accessory, 75):.1f}")
print(f"Significance of difference by permutation test (n={n_perm}): p-value = {pval}")
