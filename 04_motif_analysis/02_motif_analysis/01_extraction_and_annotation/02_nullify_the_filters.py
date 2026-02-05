#!/usr/bin/env python

import torch
import torch.nn as nn
import numpy as np
import h5py
from typing import Optional
from torch.utils.data import DataLoader, TensorDataset
from tqdm import tqdm
from my_utils import *
from DeepRloop_multi_tgts_with_bc import *
import torch
from my_utils.load_data_sets_multi_tgts import *
import pandas as pd
import os
import random
from Train_the_model_multi_tgts import recurrence
from torch.utils.data import Subset
import torch.nn.functional as F
from motif_anno import *
import os


# ---------- core ----------
@torch.no_grad()
def deeprloop_filter_analysis(
    model: nn.Module,
    data_loader: DataLoader,
    out_loc: str,
    device: torch.device,
    batch_mat,
    save_seq_effect: bool = False
):
    model.eval()
    # 1. locate layer
    flat_mod = [m for m in model.modules() if len(list(m.children())) == 0]

    # BC
    name_to_idx = {}
    idx = 0
    for name, module in model.named_modules():
        if len(list(module.children())) == 0:
            name_to_idx[name] = idx
            idx += 1
    if 'fc_batch' in name_to_idx:
        fc_batch_idx = name_to_idx['fc_batch']
        batch_correct=True
        batch_mat = torch.from_numpy(batch_mat.T).float().to(device)
    else:
        batch_correct=False
        batch_mat = None


    relu1_idx = next(i for i, m in enumerate(flat_mod) if m is model.relu1)
    fc_main_idx = next(i for i, m in enumerate(flat_mod) if m is model.fc_main)
    fc_bottleneck_idx = next(i for i, m in enumerate(flat_mod) if m is model.fc_bottleneck[0])
    num_filters = model.conv1.out_channels
    num_targets = model.fc_main.out_features

    # 2. statistics
    n_batches = 0
    n_seqs = 0
    filter_means = torch.zeros(num_filters)
    filter_stds = torch.zeros(num_filters)
    filter_infl = torch.zeros(num_filters)
    filter_infl_targets = torch.zeros(num_filters, num_targets)
    seq_effect_list = [] if save_seq_effect else None

    # 3. loss
    criterion = nn.BCELoss(reduction="sum")

    # 4. test_seqs
    num_seqs_all = len(data_loader.dataset)
    test_seqs_all = torch.zeros(num_seqs_all,4,data_loader.dataset.__getitem__(0)[0].shape[1])

    # 5. relu1 out
    relu1_demo = model.relu1(model.bn1(model.conv1(data_loader.dataset.__getitem__(0)[0].to(device).unsqueeze(0))))
    reprs_all = torch.zeros(num_seqs_all,relu1_demo.shape[1],relu1_demo.shape[2])

    mi = 0
    pbar = tqdm(data_loader, ncols=120)
    for idx,(Xb, Yb,loc) in enumerate(pbar):
        Xb, Yb = Xb.to(device), Yb.to(device)
        B = Xb.size(0)
        n_batches += 1
        n_seqs += B

        # ---- 3.1 forward propagation ----
        x = Xb
        test_seqs = Xb.clone()
        test_seqs_all[mi:mi+B] = test_seqs
        #
        for idx in range(relu1_idx + 1):
            x = flat_mod[idx](x)
        relu1_out = x.clone().cpu()  # to Relu1
        reprs = x.clone()
        reprs_all[mi:mi+B] = reprs.cpu()


        for idx in range(relu1_idx + 1, len(flat_mod)):
            if not batch_correct:
                x = flat_mod[idx](x)
                if idx == fc_main_idx:
                    final_logits = x.clone() # logits before sigmoid
            else:
                x = flat_mod[idx](x)
                if idx == fc_bottleneck_idx:
                    x = F.gelu(x)
                    x_branch = x.clone()
                    x_main = flat_mod[fc_main_idx](x_branch)
                    x_batch = flat_mod[fc_batch_idx](x_branch)
                    x_batch = torch.matmul(x_batch, batch_mat)
                    final_logits = x_main + x_batch
                    x = torch.sigmoid(final_logits)
                    break

        pred_orig = x # final 
        loss_orig = criterion(pred_orig, Yb)

        mi += B

        final_mean = final_logits.mean(0)
        final_var = final_logits.var(0, unbiased=False).clamp_min(1e-8)

        # ---- 3.2 ReLU act ----
        filter_means += relu1_out.mean(dim=(0, 2))
        filter_stds += relu1_out.permute(1, 0, 2).reshape(num_filters, -1).std(dim=1)

        # ---- 3.3 perturbation ----
        batch_seq_eff = (
            torch.zeros(B, num_filters, num_targets, device=device)
            if save_seq_effect
            else None
        )

        for fi in range(num_filters):
            # Replace with mean
            perturbed = relu1_out.clone()
            fi_mean = relu1_out[:, fi, :].mean()
            perturbed[:, fi, :] = fi_mean

            # forward propagation
            x_p = perturbed.to(device)
            for idx in range(relu1_idx + 1, len(flat_mod)):
                if not batch_correct:
                    x_p = flat_mod[idx](x_p)
                    if idx == fc_main_idx:
                        final_logits_p = x_p.clone()  # logits before sigmoid
                else:
                    x_p = flat_mod[idx](x_p)
                    if idx == fc_bottleneck_idx:
                        x_p = F.gelu(x_p)
                        x_p_branch = x_p.clone()
                        x_p_main = flat_mod[fc_main_idx](x_p_branch)
                        x_p_batch = flat_mod[fc_batch_idx](x_p_branch)
                        x_p_batch = torch.matmul(x_p_batch, batch_mat)
                        final_logits_p = x_p_main + x_p_batch
                        x_p = torch.sigmoid(final_logits_p)
                        break

            pred_p = x_p
            loss_p = criterion(pred_p, Yb)

            # 
            filter_infl[fi] += (loss_p - loss_orig).item() 
            delta = (final_mean - final_logits_p.mean(0)) / final_var 
            filter_infl_targets[fi] += delta.cpu()

            if save_seq_effect:
                batch_seq_eff[:, fi, :] = final_logits - final_logits_p

        if save_seq_effect:
            seq_effect_list.append(batch_seq_eff.cpu())

        pbar.set_postfix({"batch": n_batches})

    # ---- 4. normalization  ----
    filter_means /= n_batches 
    filter_stds /= n_batches 
    filter_infl /= n_seqs 
    filter_infl_targets /= n_batches 

    null_out_file= os.path.join(out_loc , "filter_infl.h5")
    weight_out_file= os.path.join(out_loc , "test_and_weights.hdf5")
    relu1_out_file= os.path.join(out_loc , "reprs.hdf5")
    fc_main_weight_file = os.path.join(out_loc , "fc_main_weight.hdf5")
    #
    with h5py.File(null_out_file, "w") as f:
        f.create_dataset("filter_means", data=filter_means.cpu().numpy())
        f.create_dataset("filter_stds", data=filter_stds.cpu().numpy())
        f.create_dataset("filter_infl", data=filter_infl.cpu().numpy())
        f.create_dataset("filter_infl_targets", data=filter_infl_targets.cpu().numpy())
        if save_seq_effect:
            f.create_dataset(
                "seq_filter_targets", data=torch.cat(seq_effect_list, 0).numpy()
            )
    #
    with h5py.File(weight_out_file, 'w') as f_out:
        X_tensor = test_seqs_all.cpu()
        weights_conv = model.conv1.weight.data.cpu()
        f_out.create_dataset('weights', data=weights_conv)
        f_out.create_dataset('test_in', data=X_tensor)
    #
    with h5py.File(relu1_out_file, "w") as f:
        f.create_dataset("outs", data=reprs_all.cpu().numpy())

    with h5py.File(fc_main_weight_file, "w") as f:
        weights_fc_main = model.fc_main.weight.data.cpu()
        f.create_dataset("weights_fc_main", data=weights_fc_main.cpu().numpy())


    print(f"\n DONE！")
    return reprs_all.cpu().numpy(),X_tensor

def full_ana(condition,input_loc,out_loc,model_weight_loc,device):
    recurrence(2025)
    if condition=="condition1":
        input_length = 1201
        num_targets = 27
        conv1_nus = 300
        ks1_len = 9
        hidden_dim=1024
        bottleneck_dim=384
        batch_file_loc="/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition1/merging_ratio_0.8/1201bps/batch_info.txt"
        batch_file_df = pd.read_csv(batch_file_loc, sep="\t", header=0)
        batch_matrix = batch_file_df.to_numpy()
        batch_size = 128

    elif condition=="condition2":
        input_length = 4801
        num_targets = 36
        conv1_nus = 400
        ks1_len = 5
        hidden_dim=1536
        bottleneck_dim=768
        batch_file_loc="/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition2/merging_ratio_0.2/4801bps/batch_info.txt"
        batch_file_df = pd.read_csv(batch_file_loc, sep="\t", header=0)
        batch_matrix = batch_file_df.to_numpy()
        batch_size = 512

    elif condition=="condition3":
        input_length = 639
        num_targets = 36
        conv1_nus = 400
        ks1_len = 5
        hidden_dim=2048
        bottleneck_dim=768
        # batch_file_loc="/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition3/merging_ratio_0.8/639bps/batch_info.txt"
        # batch_file_df = pd.read_csv(batch_file_loc, sep="\t", header=0)
        # batch_matrix = batch_file_df.to_numpy()
        batch_matrix =None
        batch_size = 128

    # 3. data
    fa_file_loc = input_loc+"/data_sets.fa"
    meta_loc = input_loc+"/data_sets_meta.txt"
    meta = read_meta(meta_loc)
    # pos test data
    mask = (meta['label'] == 1.0) & (meta['dataset_1'] == 'test')
    filtered = meta[mask]
    # random 1000 seqs
    sampled = filtered.sample(n=min(len(filtered), 1000), random_state=2025)
    test_set = DeepDSBDataset(fa_file_loc, sampled,data_set='dataset_'+str(1), phase="test")
    test_loader = DataLoader(test_set, batch_size=batch_size,
                              shuffle=False,
                              drop_last=False,
                              num_workers=4,
                              persistent_workers=True,
                              prefetch_factor=1)  #
    pos_series = (sampled['seqnames'].astype(str) + ':' +
                  sampled['start'].astype(int).astype(str) + '-' +
                  sampled['end'].astype(int).astype(str) +
                  '(' + sampled['strand'].astype(str) + ')')
    seq_loc_df = pd.DataFrame({
        'row_id': sampled.index,
        'pos': pos_series
    })

    seq_loc_df.to_csv(os.path.join(out_loc,'test_peak_loc.csv'), index=False)
    model = DeepRloop_BC(
        input_length=input_length,
        num_targets=num_targets,
        conv1_nus=conv1_nus,
        ks1_len=ks1_len,
        hidden_dim=hidden_dim,
        bottleneck_dim=bottleneck_dim,
        batch_matrix=batch_matrix
    ).to(device)

    checkpoint = torch.load(
        model_weight_loc + "best_model.pth",
        map_location=device
    )
    model.load_state_dict(checkpoint)

    # 4. run
    filter_outs,test_in = deeprloop_filter_analysis(
                model=model,
                data_loader=test_loader,
                out_loc=out_loc,
                device=device,
                save_seq_effect=False,
                batch_mat = batch_matrix
                )
    motif_db="/media/user/hard_disk3/DeepRloop_proj/Motif_db_construct/merging_memes/TFs_RLBPs/TFs_RLBPs_withheader.meme"
    motif_anno(filter_outs=filter_outs, weights= torch.load(
        model_weight_loc + "best_model.pth",
        map_location=device
    ),seqs_bool=test_in, out_dir=out_loc, motif_db=motif_db)
# ------------------- TEST -------------------
if __name__ == "__main__":
    """
    full_ana(condition="condition1",
             input_loc="/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition1/merging_ratio_0.8/1201bps/",
             out_loc="/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/condition1/",
             model_weight_loc="/media/user/hard_disk3/DeepRloop_proj/software/DeepRloop/saved_model/best_model/condition1/trials/stage2/trial_43/cross_val_1/",
             device="cuda:0")
    """



    full_ana(condition="condition3",
             input_loc="/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition3/merging_ratio_0.8/639bps/",
             out_loc="/media/user/hard_disk3/DeepRloop_proj/down_ana/model_interpretability/condition3/",
             model_weight_loc="/media/user/hard_disk3/DeepRloop_proj/software/DeepRloop/saved_model/best_model/condition3/trials/stage2/trial_80/cross_val_3/",
             device="cuda:0")



    """
    splitted_test_seqs_loc="/media/user/hard_disk3/DeepRloop_proj/down_ana/splitted_test_seqs/"
    for condition in ["condition1", "condition3"]:
        if condition == "condition1":
            model_weight_loc="/media/user/hard_disk3/DeepRloop_proj/software/DeepRloop/saved_model/best_model/condition1/trials/stage2/trial_43/cross_val_1/"
        elif condition == "condition3":
            model_weight_loc="/media/user/hard_disk3/DeepRloop_proj/software/DeepRloop/saved_model/best_model/condition3/trials/stage2/trial_80/cross_val_3/"
        else:
            model_weight_loc=None
        entries = os.listdir(splitted_test_seqs_loc + condition)
        for entry in entries:
            print(entry)
            seqs_loc = os.path.join(splitted_test_seqs_loc, condition,entry)
            full_ana(condition=condition,
                     input_loc=seqs_loc,
                     model_weight_loc=model_weight_loc,
                     device="cuda:0",
                     out_loc=seqs_loc)
"""
