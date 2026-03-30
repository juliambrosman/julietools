import subprocess
import sys
import glob
import os
import os.path as op
from collections import defaultdict
import itertools
from pyfaidx import Fasta
from .utils import (file_transaction, file_exists, safe_makedir, write_fa_record,
                    tmp_dir, readfa)


def prodigal(fasta, out_files, verbose=False):
    """Expected order of 4 out_files is proteins, genes, genbank, and score."""
    if file_exists(out_files):
        return out_files

    if verbose:
        print("Running Prodigal on %s" % fasta, file=sys.stderr)

    with file_transaction(out_files) as tx_out_files:
        cmd = ("prodigal -a {proteins} -d {genes} "
               "-i {fasta} -o {genbank} -p meta -s {score}"
              ).format(proteins=tx_out_files[0],
                       genes=tx_out_files[1],
                       fasta=fasta,
                       genbank=tx_out_files[2],
                       score=tx_out_files[3])
        subprocess.check_call(cmd, shell=True)
    return out_files

def run_prodigal(f, prod_dir):
    ''' run prodigal on input fasta file'''
    name = os.path.basename(f).split(".")[0].split("_")[0]
    outfiles = [os.path.join(prod_dir, name + "_proteins.fasta"),
                os.path.join(prod_dir, name + "_genes.fasta"),
                os.path.join(prod_dir, name + ".gbk"),
                os.path.join(prod_dir, name + ".scores")]
    try:
        p_proteins, p_genes, p_genbank, p_score = prodigal(f, outfiles, verbose=True)
    except Exception as inst:
        print(inst)
        print('Unable to run prodigal for {}'.format(name))
    return p_proteins


def run_batch_prodigal(falist, workingdir = "./"):
    ''' run prodigal on a list of fastas
    Args:
        falist (list): list of fasta files to run through prodigal
        workingdir (str): path to directory to write prodigal results to
    Returns:
        list of output protein files
    '''
    prod_dir = os.path.join(workingdir, 'prodigal')
    safe_makedir(prod_dir)
    out_prots = []
    for f in falist:
        try:
            p_proteins = run_prodigal(f, prod_dir)
        except Exception as inst:
            print(inst)
            continue
        out_prots.append(p_proteins)
    return out_prots