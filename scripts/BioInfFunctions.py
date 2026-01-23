# -*- coding: utf-8 -*-
"""
Created on Thu Jun  6 10:43:33 2024

@author: saeerden
"""
import subprocess
import Bio.SearchIO as BpySrc
import Bio.Phylo as BpyPhy
import numpy as np
import time

# Run HMMer: uses wsl to run HMMsearch3 on a specified set of queries and subjects
# IN:       genome:         path to amino acid fasta file as string
#           profiledb:      path to file with HMMer profiles
#           thresholds:     directory with gene calling thresholds {profile:[thresholdvalue, thresholdtype]}
#           SingleCopyBest: boolean: only report the best match above the reporting threshold? (default = no)
#           ReportToFile:   path to output tsv file as string (default = no report file)
#
# OUT:      HitDir:         Mapping of locus to profile as directory (also as tsv file if specified)

def runHMMer(genome, profiledb, thresholds, SingleCopyBest = False, ReportToFile = None):
       
    # hmmer_command = f"hmmsearch --domtblout hmmoutput.txt \"{profiledb}\" \"{genome}\""
    hmmer_command = f'hmmsearch --domtblout hmmoutput.txt "{profiledb}" "{genome}" > /dev/null 2>&1'
    subprocess.run(hmmer_command, shell=True, check=True)
    time.sleep(0.2)
    # hmm_command = ["wsl", "hmmsearch", "--domtblout", "hmmoutput.txt", f"\"{profiledb}\"", f"\"{genome}\""]
    # process = subprocess.Popen(hmm_command, stdout=subprocess.PIPE, universal_newlines=True)
    
    results = BpySrc.parse('hmmoutput.txt', 'hmmsearch3-domtab')
    HitDir = {}
    BestHits = {}
    for result in results:
        for hit in result.hits:
            if hit.query_id in thresholds:
                threshold = thresholds[hit.query_id]
            else :
                threshold = [0, None]
            passed = False
            
            if threshold[1] == "full":          #Check full bitscore
                if hit.bitscore > float(threshold[0]):
                    passed = True
                    score = hit.bitscore
    
            elif threshold[1] == "domain":      #Check domain-specific bitscore
                for hsp in hit.hsps:
                    if hsp.bitscore > float(threshold[0]):
                        passed = True
                        score = hsp.bitscore
                  
            elif threshold[1] == "evalue":      #Check e-value
                if hit.evalue < threshold[0] and (hsp.query_span/result.seq_len) > 0.75:
                    passed = True        
                    score = hit.evalue
                  
            else:                               #No threshold specified: arbitrary e-value and query cover threshold 
                if hit.evalue < 1e-20 and (hsp.query_span/result.seq_len) > 0.75:
                    passed = True
                    score = hit.evalue
            
            #If we only want the best hit per profile: keep directory of best matches per profile
            if SingleCopyBest:
                if passed:
                    if hit.query_id in BestHits.keys():
                        if (threshold[1] == "full" or threshold[1] == "domain") and score < BestHits[hit.query_id][1]:
                            continue
                        elif score > BestHits[hit.query_id][1]:
                            continue
                    
                    
                    BestHits[hit.query_id] = [hit.id, score]
        
            #If we want any match: add all hits directly to hitlist    
            else:
                if passed:
                    if hit.id in HitDir:
                        HitDir[hit.id].append(hit.query_id)
                    else:
                        HitDir[hit.id] = [hit.query_id]
    
    #If we only want the best hit per profile: change directory to output format
    if SingleCopyBest:
        for profile in BestHits:
            if BestHits[profile][0] in HitDir:
                HitDir[BestHits[profile][0]].append(profile)
            else:
                HitDir[BestHits[profile][0]] = [profile]
    
    
    if not ReportToFile == None:
        outputstr = "\n".join(f"{key}\t"+','.join(values) for key, values in HitDir.items())
        
        with open(ReportToFile, "w") as file:
            file.write(outputstr)
            
    return HitDir


# Build Phylogenetic tree: uses MAFFT and FastTree to construct a phylogenetic tree of a supplied set of sequences
# IN:       SeqFile:        path to nucleotide fasta file as string
#           OutputDir:      directory path to write files to as string (same name as SeqFile)
# OUT:      tree:           Tree Object 
                
def makePhyloTree(SeqFile, OutputDir):
    
    #Get file name from SeqFile
    basename = SeqFile.split("/")[-1]
    idx = basename.rfind('.')
    if idx != -1:
        basename = basename[:idx]
    
    mafft_command = f"mafft \"{SeqFile}\" > \"{OutputDir}/{basename}.msa\""
    subprocess.call(mafft_command, shell=True)

    fasttree_command = f"FastTree -nt \"{OutputDir}/{basename}.msa\" > \"{OutputDir}/{basename}_tree.nwk\""
    subprocess.call(fasttree_command, shell=True)

    nwk_file = f"{OutputDir}/{basename}_tree.nwk"
    tree = BpyPhy.read(nwk_file, "newick")

    return tree

# Use Fitch's algorithm to calculate minimum number of gain/loss events per gene to explain presence/absence
# IN:       tree:           A phylogenetic tree object (biopython)
#           states:         A dataframe of binary states (rows = tree leaves, columns = genes)
# OUT:      statechanges:   A dataframe giving the minimum number of state changes per gene to explain the tree

def FitchParsimony(tree, states):
    states_ancestors = states.copy().map(lambda x: {x})
    statechanges = np.zeros((len(states_ancestors.columns)))

    for i, node in enumerate(tree.get_nonterminals(order="postorder")[:-1]):
        node.name = f"int_{i}"
        
        c1 = states_ancestors.loc[node.clades[0].name.split(" ")[-1],:].values
        c2 = states_ancestors.loc[node.clades[1].name.split(" ")[-1],:].values
        
        statechanges += np.array([1 if len(c1[n].intersection(c2[n]))==0 else 0 for n in range(len(c1))])
        cnode = [c1[n].intersection(c2[n]) if c1[n].intersection(c2[n]) else c1[n].union(c2[n]) for n in range(len(c1))]
        states_ancestors.loc[node.name] = cnode
    return statechanges

