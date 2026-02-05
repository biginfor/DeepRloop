from DeepRloop_multi_tgts_with_bc  import *
import pandas as pd
from my_utils.load_data_sets_multi_tgts import *
from tqdm import tqdm
from sklearn.metrics import ( roc_auc_score, average_precision_score
)
from Train_the_model_multi_tgts_optuna_stage2 import recurrence
#
# DeepRloop_strand_best_model.pth
condition1_best_model="/media/user/hard_disk3/DeepRloop_proj/software/DeepRloop/saved_model/best_model/condition1/trials/stage2/trial_43/cross_val_1/"
# DeepRloop_DRIP_best_model.pth
condition3_best_model="/media/user/hard_disk3/DeepRloop_proj/software/DeepRloop/saved_model/best_model/condition3/trials/stage2/trial_80/cross_val_3/"



def validate_model(model, tqdm_loader, device):
    model.eval()
    all_labels = []
    all_preds = []
    #
    with torch.no_grad():
        for idx,(inputs, labels,loc) in enumerate(tqdm_loader):
            inputs, labels = inputs.to(device), labels.to(device)
            probs = model(inputs)
            #
            all_labels.append(labels.cpu().numpy())
            all_preds.append(probs.cpu().numpy())
            #
    all_labels = np.concatenate(all_labels, axis=0)
    all_preds = np.concatenate(all_preds, axis=0)

    results = []
    for i in range(all_labels.shape[1]):
        try:
            auc_roc = roc_auc_score(all_labels[:, i], all_preds[:, i])
            auc_prc = average_precision_score(all_labels[:, i], all_preds[:, i])
        except ValueError:
            auc_roc, auc_prc = 0.0, 0.0
        results.append({
            'auc_roc': auc_roc,
            'auc_prc': auc_prc,
        })
    result_df = pd.DataFrame(results)

    return result_df

def get_valid_out(input_length,
                  num_targets,
                  conv1_nus,
                  ks1_len,
                  hidden_dim,
                  bottleneck_dim,
                  batch_matrix,
                  device,
                  batch_size,
                  model_path,
                  val_data_loc,
                  val_data_id,
                  save_loc,
                  condition):
    recurrence(2025)
    model = DeepRloop_BC(
        input_length=input_length,
        num_targets=num_targets,
        conv1_nus=conv1_nus,
        ks1_len=ks1_len,
        hidden_dim=hidden_dim,
        bottleneck_dim=bottleneck_dim,
        batch_matrix=batch_matrix
    ).to(device)
    #
    checkpoint = torch.load(
        model_path,
        map_location=device
    )
    #
    model.load_state_dict(checkpoint,strict=False)
    #
    fa_file_loc_val = val_data_loc + "/data_sets.fa"
    meta_loc_val = val_data_loc + "/data_sets_meta.txt"
    meta_val = read_meta(meta_loc_val)
    target_cols = [col for col in meta_val.columns if col.startswith(('SRP', 'ERP'))]
    #
    val_set = DeepDSBDataset(fa_file_loc_val, meta_val,
                             data_set='dataset_' + str(val_data_id), phase="valid")
    valid_loader = DataLoader(val_set, batch_size=batch_size,
                              shuffle=False,
                              drop_last=False,
                              num_workers=0,
                              persistent_workers=False,
                              prefetch_factor=None,
                              pin_memory=True)
    tqdm_loader = tqdm(valid_loader, ncols=100, desc=f"Validating...", unit=" batch ",mininterval=10,leave=False)
    result_df = validate_model(model, tqdm_loader, device)
    result_df.insert(0,'target_name',target_cols)
    result_df = result_df.set_index('target_name')
    filename = save_loc + "validating_record_"+condition+".csv"
    result_df.to_csv(filename)

# condition1
batch_file_loc="/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition1/merging_ratio_0.8/1201bps/batch_info.txt"
batch_file_df = pd.read_csv(batch_file_loc, sep="\t", header=0)
batch_matrix = batch_file_df.to_numpy()
get_valid_out(input_length=1201,
              num_targets=27,
              conv1_nus=300,
              ks1_len=9,
              hidden_dim=1024,
              bottleneck_dim=384,
              batch_matrix=batch_matrix,
              device="cuda:0",
              batch_size = 128,
              model_path = "/media/user/hard_disk3/DeepRloop_proj/software/DeepRloop/saved_model/best_model/condition1/trials/stage2/trial_43/cross_val_1/best_model.pth",
              val_data_loc="/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition1/merging_ratio_0.8/1201bps/",
              val_data_id=1,
              save_loc="/media/user/hard_disk3/DeepRloop_proj/down_ana/eval_the_model/validating_best_model/",
              condition="condition1")

# condition3
batch_file_loc="/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition3/merging_ratio_0.8/639bps/batch_info.txt"
batch_file_df = pd.read_csv(batch_file_loc, sep="\t", header=0)
batch_matrix = batch_file_df.to_numpy()
get_valid_out(input_length=639,
              num_targets=36,
              conv1_nus=400,
              ks1_len=5,
              hidden_dim=2048,
              bottleneck_dim=768,
              batch_matrix=batch_matrix,
              device="cuda:0",
              batch_size = 128,
              model_path = "/media/user/hard_disk3/DeepRloop_proj/software/DeepRloop/saved_model/best_model/condition3/trials/stage2/trial_80/cross_val_3/best_model.pth",
              val_data_loc="/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition3/merging_ratio_0.8/639bps/",
              val_data_id=1,
              save_loc="/media/user/hard_disk3/DeepRloop_proj/down_ana/eval_the_model/validating_best_model/",
              condition="condition3")