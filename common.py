import h5py
import math
import numpy as np
import re
import threading
import time
from scipy.stats import hypergeom
from subprocess import Popen, PIPE

DEFAULT_THRESHOLD = 0.05
NUM_ORDERS = 11
TABIX_BIN = 'tabix'
_PLACEHOLDER_GENE_NAMES = frozenset({"none", "null", "undefined", "nan"})
_CHROMOSOME_RE = re.compile(r"^[^:\s/-][^:\s/]*$")


class TabixQueryError(RuntimeError):
    """Raised when a tabix subprocess fails or cannot be executed."""

    def __init__(self, message, returncode=None, stderr=None):
        super().__init__(message)
        self.returncode = returncode
        self.stderr = stderr


def filter_valid_gene_names(genes):
    """
    Returns trimmed gene names excluding None, non-strings, empty strings,
    and placeholder values such as 'None' or 'null'.
    """
    if genes is None:
        return []
    valid = []
    for gene in genes:
        if isinstance(gene, str):
            stripped = gene.strip()
            if stripped and stripped.lower() not in _PLACEHOLDER_GENE_NAMES:
                valid.append(stripped)
    return valid


def format_tabix_interval(chromosome, start, end):
    """
    Convert a 0-based half-open genomic interval [start, end) to a
    1-based inclusive tabix BED query string 'chr:start+1-end'.
    """
    if not isinstance(chromosome, str) or not _CHROMOSOME_RE.match(chromosome.strip()):
        raise ValueError("Invalid chromosome for tabix query")
    if (
        isinstance(start, (bool, np.bool_))
        or isinstance(end, (bool, np.bool_))
        or not isinstance(start, (int, np.integer))
        or not isinstance(end, (int, np.integer))
    ):
        raise ValueError("Interval start and end must be integers")
    start_i = int(start)
    end_i = int(end)
    if start_i < 0:
        raise ValueError(f"Interval start must be non-negative (got {start_i})")
    if end_i <= start_i:
        raise ValueError(
            f"Half-open interval end must be greater than start (got [{start_i}, {end_i}))"
        )
    return f"{chromosome.strip()}:{start_i + 1}-{end_i}"


def validate_p_threshold(threshold):
    """Validate a p-value threshold as a finite real number in (0, 1]."""
    if isinstance(threshold, (bool, np.bool_)) or not isinstance(
        threshold, (int, float, np.integer, np.floating)
    ):
        raise ValueError("Parameter 'threshold' must be a finite number in (0, 1]")
    val = float(threshold)
    if not math.isfinite(val) or val <= 0.0 or val > 1.0:
        raise ValueError("Parameter 'threshold' must be a finite number in (0, 1]")
    return val

# index functions
def fetch_indices_scores(
    order, 
    chromosome, 
    factor_index, 
    dataset_name, 
    file_path
):
    """
    Fetches the order 14 positional indices for a given order, chromosome, factor index, 
    and dataset name. Returns an empty array if the indices are not found.
    """
    filter_key = f"{order}.{chromosome}.{dataset_name}.{factor_index}"
    with h5py.File(file_path, 'r') as f:
        try:
            indices_scores = f[filter_key][:]
        except KeyError:
            indices_scores = np.array([], dtype="int32")
    return indices_scores


def preload_preview_indices(index_path, max_order=NUM_ORDERS):
    """
    Function to preload all indices to be used for filter previews up through the max order
    """
    preload_time = time.time()
    preloaded_indices = {}
    
    with h5py.File(index_path, 'r') as f:

        # find all the datasets less than or equal to the max order
        datasets = list(f.keys())
        datasets = [d for d in datasets if int(d.split('.')[0]) <= max_order]
        
        # preload indices for each dataset
        for d in datasets:

            # create chromosome independent key
            order, chrm, dataset_name, factor_index = d.split('.')
            key = f"{order}.{dataset_name}.{factor_index}"

            # all factor instances across chromosomes are saved together in a list
            if key not in preloaded_indices:
                preloaded_indices[key] = []
            
            # add to factorXorder list
            preloaded_indices[key].append({
                "chromosome": chrm,
                "order": int(order), 
                "index": int(factor_index), 
                "dataset_name": dataset_name, 
                "indices": f[d][:, 0].astype("int32"), 
                "scores": f[d][:, 1].astype("float32")
            })

    # save the order through which indices have been preloaded
    preloaded_indices['max_order'] = max_order
            
    print(f"Time to preload indices for filter previews: {time.time() - preload_time}", flush=True)
    return preloaded_indices


# hilbert order conversion
def hilbert_pos_to_order(pos, frm, to):
    """
    Converts an array of hilbert positions from one order to another
    """
    return np.floor(pos / pow(4.0, frm - to)).astype(int)


def _decode_tabix_line(line):
    if isinstance(line, bytes):
        text = line.decode('utf-8', errors='replace')
    else:
        text = str(line)
    return text.rstrip('\r\n').split('\t')


# query tabix files
def tabix_query(query, path):
    """
    Queries a tabix file for provided genomic coordinates (chr:start-end)
    Return all the overlapping hits.

    Raises TabixQueryError if tabix cannot be executed or exits with a
    non-zero status, discarding any partial stdout rows.
    """
    if not isinstance(query, str) or not query.strip() or query.lstrip().startswith('-'):
        raise TabixQueryError("Invalid tabix query")
    hits = []
    stderr_chunks = []

    def _drain_stderr(stream, limit=4096):
        if stream is None:
            return
        captured = 0
        try:
            while True:
                chunk = stream.read(4096)
                if not chunk:
                    break
                if captured < limit:
                    keep = chunk[:limit - captured]
                    stderr_chunks.append(keep)
                    captured += len(keep)
        except Exception:
            pass

    try:
        with Popen([TABIX_BIN, '-f', str(path), query], stdout=PIPE, stderr=PIPE) as process:
            stderr_thread = threading.Thread(
                target=_drain_stderr,
                args=(process.stderr,),
                daemon=True,
            )
            stderr_thread.start()
            try:
                if process.stdout is not None:
                    for line in process.stdout:
                        hits.append(_decode_tabix_line(line))
            finally:
                if process.stdout is not None:
                    process.stdout.close()
                stderr_thread.join()
    except OSError as exc:
        raise TabixQueryError("tabix execution failed") from exc

    if process.returncode != 0:
        raw_stderr = b"".join(
            chunk if isinstance(chunk, bytes) else str(chunk).encode("utf-8", errors="replace")
            for chunk in stderr_chunks
        )
        stderr_text = raw_stderr.decode("utf-8", errors="replace").strip()
        raise TabixQueryError(
            f"tabix exited with status {process.returncode}",
            returncode=process.returncode,
            stderr=stderr_text,
        )

    return hits


class GenesetEnrichment:
    def __init__(self, geneset_file_path):
        self.gsXgene, self.genes, self.genesets = self._load_data(geneset_file_path)
        self._gene_universe = frozenset(self.genes.tolist())
        
    def _load_data(self, file_path):
        """
        Loads the binary matrix data from h5 file
        """
        # load binary matrix, gene names, and geneset names
        with h5py.File(file_path, 'r') as f:
            gsXgene = f['bin'][:]
            genes = np.char.decode(f['genes'][:])
            genesets = np.char.decode(f['genesets'][:])

        return gsXgene, genes, genesets
            
    def perform_geneset_hypergeometric_test(self, genes_for_test, membership=False, bonferroni=False):
        """
        Performs hypergeometric test with provided list of genes to determine enrichment for each geneset.
        Returns a list of p-values for each geneset. If membership is True, returns a boolean array of 
        geneset membership for test genes.
        """
        start = time.time()

        # filter out empty/null/placeholder names and intersect with the tested universe
        # before deduplicating so out-of-universe symbols do not inflate sample size N
        valid_genes = filter_valid_gene_names(genes_for_test)
        gene_universe = getattr(self, "_gene_universe", None)
        if gene_universe is None:
            gene_universe = frozenset(self.genes.tolist())
        tested_genes = np.array(
            sorted(gene_universe.intersection(valid_genes)),
            dtype=self.genes.dtype,
        )

        # perform hypergeometric test for each geneset
        M = len(self.genes)  # total number of genes
        N = len(tested_genes)  # number of provided genes in the tested universe
        n = np.count_nonzero(self.gsXgene, axis=1)  # number of genes in each geneset
        k = np.count_nonzero(self.gsXgene[:, np.isin(self.genes, tested_genes)], axis=1)  # number of the provided genes in each geneset

        
        if membership:
            # find the genesets in which genes have membership
            p = k > 0
        elif M == 0:
            p = np.ones(len(self.genesets), dtype=float)
        else:
            # Perform the hypergeometric test
            p = hypergeom.sf(k-1, M, n, N)

            # bonferroni correction
            p = (p * len(self.genesets)).clip(max=1) if bonferroni else p

        print(f"Time to calculate enrichments for each geneset: {time.time() - start}", flush=True)
        return p
            
    def generate_geneset_return_data(self, p, threshold=DEFAULT_THRESHOLD):
        """
        Sorts the p-values and genesets and returns a list of genesets with p-values less than threshold
        """
        start = time.time()
        threshold_val = validate_p_threshold(threshold)

        # sort by p-value (or membership)
        sort_order = np.argsort(p)
        p_sorted = p[sort_order]
        genesets_sorted = self.genesets[sort_order]

        if p.dtype == bool:
            # return genesets in which there is membership
            return_list = [
                {
                    "geneset": gs,
                    "genes": self.genes[self.gsXgene[i]].tolist()
                } for gs, p, i in zip(genesets_sorted, p_sorted, sort_order) if p
            ]

        else:
            return_list = [
                {
                    "geneset": gs, 
                    "p": float(p), 
                    "genes": self.genes[self.gsXgene[i]].tolist()
                } for gs, p, i in zip(genesets_sorted, p_sorted, sort_order) if p < threshold_val
            ]

        print(f"Time to generate geneset return data: {time.time() - start}", flush=True)
        return return_list
    
    def get_geneset_genes(self, geneset):
        """
        Collects the genes in a geneset
        
        Args:
            geneset (str): The name of the geneset
            
        Returns:
            list: List of genes in the geneset
            
        Raises:
            ValueError: If geneset is not found
        """
        try:
            geneset_genes = self.genes[self.gsXgene[self.genesets == geneset][0]]
            return geneset_genes.tolist()

        except IndexError:
            raise ValueError(f"Geneset '{geneset}' not found")