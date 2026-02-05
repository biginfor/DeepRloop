import numpy as np
import torch
from torch.utils.data import Dataset,  WeightedRandomSampler, DataLoader, TensorDataset
import datatable as dt
import re
#
def read_fasta(file_path):
    """
    Read FASTA file and return sequence list
    :param file_path: FASTA file path
    :return: sequence list
    """
    sequences = []
    locations = []

    with open(file_path, 'r') as file:
        sequence = ""
        for line in file:
            line = line.strip()
            if line.startswith(">"):
                if sequence:
                    sequences.append(sequence)
                header = line[1:]
                header = header.replace("(+)", "").replace("(-)", "").replace(
                    "(.)", "")
                chr,pos = header.split(":")
                start,end = pos.split("-")
                locations.append((chr,int(start),int(end)))
                sequence = ""
            else:
                sequence += line.upper()  
        if sequence:
            sequences.append(sequence)
    return sequences,locations
#A[1000]C[0100]T[0001]G[0010]

def one_hot_encode(seq, alphabet="ACGT"):
    """one-hot encoding of a single DNA sequence"""
    char_to_idx = {char: idx for idx, char in enumerate(alphabet)}
    seq_len = len(seq)
    alphabet_size = len(alphabet)
    one_hot = np.zeros((seq_len, alphabet_size), dtype=np.float32)
    for i, char in enumerate(seq):
        idx = char_to_idx.get(char, -1)
        if idx != -1:
            one_hot[i, idx] = 1.0
    return torch.from_numpy(one_hot)

def process_fasta_file(file_path, alphabet='ACGT'):
    """
    Read a FASTA file and perform one-hot encoding
    :param file_path: FASTA file path
    :param alphabet: 'ACGT'
    :return: List of one-hot encoded tensors
    """
    sequences,locs = read_fasta(file_path)
    seq_len = len(sequences[0])
    num_seqs = len(sequences)
    alphabet_size = len(alphabet)
    # 
    encoded_array = np.zeros((num_seqs, seq_len, alphabet_size),
                             dtype=np.float32)
    # Character to Index
    char_to_idx = {char: idx for idx, char in enumerate(alphabet)}

    for i, seq in enumerate(sequences):
        # Sequence to Index
        indices = np.array([char_to_idx.get(char, -1) for char in seq],
                           dtype=np.int8)
        # Index to one-hot 
        one_hot = np.zeros((len(seq), alphabet_size), dtype=np.float32)
        valid_mask = indices !=-1
        one_hot[np.arange(len(seq))[valid_mask], indices[valid_mask]] = 1
        # save
        encoded_array[i, :len(seq), :] = one_hot

    tensor = torch.from_numpy(encoded_array)
    return tensor,locs


def read_meta(file_path, sep="\t"):
    """
    Read meta-info and trun it into df
    :param file_path: META file path
    :param sep: delimiter
    :return: Pandas DataFrame
    """
    header = dt.fread(file_path, sep=sep, max_nrows=0, header=True)
    all_cols = header.names  
    float_cols = {c: dt.float32 for c in all_cols
                  if c.startswith(('ERP', 'SRP','label'))}
    meta = dt.fread(file_path, sep=sep, nthreads=2, header=True,columns=float_cols).to_pandas()
    return meta


def read_meta_ind_test(file_path, sep="\t"):
    """
    Read meta-info and trun it into df for independent testing
    :param file_path: META file path
    :param sep: delimiter
    :return: Pandas DataFrame
    """
    header = dt.fread(file_path, sep=sep, max_nrows=0, header=True)
    all_cols = header.names  
    float_cols = {all_cols[i]: dt.float32  for i in range(len(all_cols)) if i in range(9, len(all_cols)) or i ==6 }
    meta = dt.fread(file_path, sep=sep, nthreads=2, header=True,columns=float_cols).to_pandas()
    return meta



class DeepDSBDataset(Dataset):
    def __init__(self, fasta_path, meta, phase,data_set):
        self.sequences, self.locations = read_fasta(fasta_path)
        self.meta = meta
        self.indices = meta.index[meta[data_set] == phase].tolist()

    def __len__(self):
        return len(self.indices)

    def __getitem__(self, idx):
        real_idx = self.indices[idx]
        seq = self.sequences[real_idx]
        x = one_hot_encode(seq).transpose(0, 1)
        y_cols = [c for c in self.meta.columns if re.match(r'^(ERP|SRP)', c)]
        y = torch.tensor(self.meta.loc[real_idx, y_cols].values.tolist(),dtype=torch.float32)
        loc = self.locations[real_idx]
        return x, y,loc




class DeepDSBindTestDataset(Dataset):
    def __init__(self, fasta_path, meta, phase,data_set):
        self.sequences, self.locations = read_fasta(fasta_path)
        self.meta = meta
        self.indices = meta.index[meta[data_set] == phase].tolist()

    def __len__(self):
        return len(self.indices)

    def __getitem__(self, idx):
        real_idx = self.indices[idx]
        seq = self.sequences[real_idx]
        x = one_hot_encode(seq).transpose(0, 1)
        y_cols = [self.meta.columns[i] for i in range(9, len(self.meta.columns))]
        y = torch.tensor(self.meta.loc[real_idx, y_cols].values.tolist(),dtype=torch.float32)
        loc = self.locations[real_idx]
        return x, y,loc


class DeepDSBPredictDataset(Dataset):
    def __init__(self, fasta_path):
        self.sequences, self.locations = read_fasta(fasta_path)
    def __len__(self):
        return len(self.sequences)
    def __getitem__(self, idx):
        seq = self.sequences[idx]
        x = one_hot_encode(seq).transpose(0, 1)
        loc = self.locations[idx]
        return x, loc




def make_weighted_sampler(label_matrix, power=0.5, zero_sample_ratio=0.5):

    if isinstance(label_matrix, torch.Tensor):
        label_matrix = label_matrix.cpu().numpy()

    # Positive ratio of each label
    pos_rate = label_matrix.mean(axis=0)  # shape = (L,)
    inv_freq = 1.0 / (pos_rate + 1e-8)    

    # 
    inv_freq = inv_freq ** power

    # 
    sample_weights = np.dot(label_matrix, inv_freq)

    # All 0 samples
    zero_mask = np.all(label_matrix == 0, axis=1)

    if zero_mask.any():
        positive_weights = sample_weights[~zero_mask]
        if len(positive_weights) > 0:
            # 
            n_zero = zero_mask.sum()
            # weight ratio
            zero_weight_total = zero_sample_ratio / (1 - zero_sample_ratio) * positive_weights.sum()
            target_zero_weight = zero_weight_total / n_zero
            sample_weights[zero_mask] = target_zero_weight

    # normalization
    sample_weights = sample_weights / sample_weights.sum()

    # Tensor
    sample_weights = torch.from_numpy(sample_weights).float()

    sampler = WeightedRandomSampler(
        weights=sample_weights,
        num_samples=len(sample_weights),
        replacement=True
    )
    return sampler, sample_weights
