import pandas as pd
import os
import os.path as op

import networkx as nx
import community



def load_fastani_results(fastani_out, scgc=True):
    '''
    removes self-hits, 
    keeps only one pair-wise comparison (the one with the highest ANI) per SAG pair
    '''
    
    df = pd.read_csv(fastani_out, sep="\t", names=['Genome A','Genome B','fastani_ani','fastani_frag_mappings','fastani_total_frags'])

    df = df[df['Genome A'] != df['Genome B']].copy()

    comps = []

    for i, l in df.iterrows():
        genome_pair_string = "_".join(sorted([l['Genome A'], l['Genome B']]))
        comps.append(genome_pair_string)

    df['comp'] = comps
    
    if scgc:
        df['Genome A'] = [op.basename(i).split("_")[0] for i in df['Genome A']]
        df['Genome B'] = [op.basename(i).split("_")[0] for i in df['Genome B']]

    dedupdf = df.sort_values(by='fastani_ani', ascending=False).drop_duplicates(subset='comp', keep='first')
    return dedupdf





def load_pyani_results(pyani_outdir, method='ANIb', scgc=True):
    identity = op.join(pyani_outdir,'{}_percentage_identity.tab'.format(method))
    lengths = op.join(pyani_outdir, '{}_alignment_lengths.tab'.format(method))
    coverage = op.join(pyani_outdir, '{}_alignment_coverage.tab'.format(method))
    hadamard = op.join(pyani_outdir, '{}_hadamard.tab'.format(method))
    simerrors = op.join(pyani_outdir, '{}_similarity_errors.tab'.format(method))
    
    load_matrix_table = lambda metric, table: pd.read_csv(table, sep="\t").melt(id_vars='Unnamed: 0', var_name='Genome B', value_name=metric).rename(columns={'Unnamed: 0':'Genome A'})
    
    idf = load_matrix_table('ani', identity)
    ldf = load_matrix_table('ani_aln_len', lengths)
    cdf = load_matrix_table('ani_aln_cov', coverage)
    edf = load_matrix_table('ani_similarity_errs', simerrors)
    
    bdf = idf.merge(ldf).merge(cdf).merge(edf)
    bdf = bdf[bdf['Genome A'] != bdf['Genome B']]

    comps = []

    for i, l in bdf.iterrows():
        lst = [l['Genome A'], l['Genome B']]
        lst.sort()
        string = "{}_{}".format(lst[0], lst[1])
        comps.append(string)
    bdf['comp'] = comps
    bdf = bdf.sort_values(by=['comp','ani'], ascending=False)
    
    if scgc:
        bdf['Genome A'] = [i.split("_")[0] for i in bdf['Genome A']]
        bdf['Genome B'] = [i.split("_")[0] for i in bdf['Genome B']]
    
    dfa = bdf.drop_duplicates(subset=['comp'], keep='first')
    dfb = bdf.drop_duplicates(subset=['comp'], keep='last')
    dfa.rename(columns={'ani_aln_cov':'ani_aln_cov_ab', 'ani_aln_len':'ani_aln_len_ab', 
                       'ani_similarity_errs':'ani_similarity_errs_ab'}, inplace=True)
    dfb.rename(columns={'ani_aln_cov':'ani_aln_cov_ba', 'ani_aln_len':'ani_aln_len_ba', 
                       'ani_similarity_errs':'ani_similarity_errs_ba'}, inplace=True)

    dfab = dfa.merge(dfb[['comp', 'ani_aln_cov_ba','ani_aln_len_ba','ani_similarity_errs_ba']], on='comp', how='outer')
    return dfab


def cluster_network(df, names=['Genome A','Genome B'], threshold = .90, metric = 'ani'):
    '''
    clusters nodes over specified metric threshold
    Args:
    df: pandas dataframe
    names: list of the names of the columns identifying node pairs
    threshold: minimum threshold for clustering
    metric: name of the column that contains the metric to be used for setting the minimum threshold
    
    Returns: pandas dataframe of nodes ('sample' column) and clusters they belong to ('group' column)
    '''
    subdf = df[df[metric] >= threshold]
    nodes = list(set(list(subdf[names[0]]) + list(subdf[names[1]])))
    g = nx.Graph()
    g.add_nodes_from(nodes)
    edges = [(l[names[0]], l[names[1]]) for i, l in subdf.iterrows()]
    g.add_edges_from(edges)
    partition = community.best_partition(g)
    clusters = pd.DataFrame.from_dict(partition, orient='index').reset_index().rename(columns={"index":'sample', 0:'group'})
    return clusters