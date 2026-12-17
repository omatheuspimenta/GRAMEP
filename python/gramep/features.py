"""Sparse sample-by-k-mer count matrix."""

import json
from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_matrix

from gramep import utilrs


@dataclass(frozen=True)
class FeatureMatrix:
    """Sparse sample-by-k-mer count matrix with sample and column labels."""

    matrix: csr_matrix
    sample_ids: list[str]
    sample_classes: list[str]
    kmers: list[str]


def count_matrix(
    samples: tuple[str, str], kmers: list[str], config: dict
) -> FeatureMatrix:
    """Count `kmers` across `samples` and return a `FeatureMatrix`."""
    raw = utilrs.count_matrix(samples, kmers, json.dumps(config))
    indptr = np.frombuffer(raw['indptr'], dtype='<i8').copy()
    indices = np.frombuffer(raw['indices'], dtype='<i4').copy()
    data = np.frombuffer(raw['data'], dtype='<u4').copy()
    shape = (raw['n_rows'], raw['n_cols'])
    matrix = csr_matrix((data, indices, indptr), shape=shape)
    return FeatureMatrix(
        matrix=matrix,
        sample_ids=raw['sample_ids'],
        sample_classes=raw['sample_classes'],
        kmers=raw['kmers'],
    )
