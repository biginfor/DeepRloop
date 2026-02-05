import argparse
import torch
import torch.nn as nn
import torch.optim as optim
from torch.utils.data import DataLoader
import numpy as np
from my_utils.load_data_sets_multi_tgts import *
from DeepRloop_multi_tgts_with_bc  import *
from tqdm import tqdm
import random
import os
from sklearn.metrics import roc_curve, roc_auc_score
from timm.scheduler.cosine_lr import CosineLRScheduler
import pandas as pd
from sklearn.metrics import (
    confusion_matrix, roc_curve, precision_recall_curve,
    auc, roc_auc_score, average_precision_score
)
from my_utils.focal_loss import FocalLoss
import optuna
from my_utils.optuna_utils_stage2 import *
from functools import partial
from optuna.samplers import TPESampler
import gc
#
def recurrence(seed):
    # seed ref. https://blog.csdn.net/hxxjxw/article/details/120160135
    random.seed(seed)
    np.random.seed(seed)
    os.environ['PYTHONHASHSEED'] = str(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)
    torch.backends.cudnn.benchmark = False
    torch.backends.cudnn.deterministic = True

# validation
def validate_model(model, tqdm_loader, criterion, device):
    model.eval()
    running_loss = 0.0
    all_labels = []
    all_preds = []
    #
    with torch.no_grad():
        for idx,(inputs, labels,loc) in enumerate(tqdm_loader):
            inputs, labels = inputs.to(device), labels.to(device)
            probs = model(inputs)
            loss = criterion(probs, labels)
            running_loss += loss.item()
            #
            all_labels.append(labels.cpu().numpy())
            all_preds.append(probs.cpu().numpy())
            #
            if (idx + 1) % 200 == 0 or (idx + 1) == len(tqdm_loader):
                tqdm_loader.set_postfix({
                    "valid_loss": f"{running_loss / (idx + 1):.3f}",
                    #"valid_auc": f"{batches_auc:.3f}",
                    #"valid_auprc": f"{batches_auprc:.3f}"
                })
    all_labels = np.concatenate(all_labels, axis=0)
    all_preds = np.concatenate(all_preds, axis=0)

    #  multi-label metrics (macro average)
    try:
        val_auc_epoch = roc_auc_score(all_labels, all_preds, average='macro')
        val_auprc_epoch = average_precision_score(all_labels, all_preds, average='macro')
    except ValueError:
        val_auc_epoch, val_auprc_epoch = 0.0, 0.0

    # accuracy: threshold = 0.5
    preds_binary = (all_preds >= 0.5).astype(int)
    val_acc_epoch = (preds_binary == all_labels).mean()

    val_loss_epoch = running_loss / len(tqdm_loader)
    return val_loss_epoch, val_acc_epoch,val_auc_epoch,val_auprc_epoch


# save record
def save_training_history_to_csv(training_history,save_loc):
    filename=save_loc+"/training_history.csv"
    df = pd.DataFrame(training_history)
    df['Epoch'] = range(1, len(df) + 1)
    df = df[['Epoch', 'train_loss', 'train_acc','train_auc','train_auprc' ,'val_loss', 'val_acc','val_auc','val_auprc','lr']]
    df.to_csv(filename, index=False)

# train
def train_model(model, train_loader, valid_loader, criterion, optimizer, scheduler,save_loc,num_epochs=20,early_stopping_patience=30,device='cuda:0'):
    early_stopping_counter=0
    # log training process
    training_history = {
        'train_loss': [],
        'train_acc': [],
        'train_auc': [],
        'train_auprc': [],
        'val_loss': [],
        'val_acc': [],
        'val_auc': [],
        'val_auprc': [],
        'lr': []
    }
    if not os.path.exists(save_loc):
        os.makedirs(save_loc)
    #
    best_val_auprc = 0
    #
    model.train()
    for epoch in range(num_epochs):
        running_loss = 0.0
        all_labels = []
        all_preds = []
        #
        tqdm_train_loader = tqdm(train_loader, ncols=100, desc=f"Training:Epoch {epoch+1}/{num_epochs}", unit=" batch ",mininterval=10,leave=False)
        epoch_last_lr = optimizer.state_dict()['param_groups'][0]['lr']
        for idx,(inputs, labels,loc) in enumerate(tqdm_train_loader):
            inputs, labels = inputs.to(device), labels.to(device)
            optimizer.zero_grad()
            probs = model(inputs)
            loss = criterion(probs, labels)
            loss.backward()
            optimizer.step()
            running_loss += loss.item()
            #
            all_labels.append(labels.detach().cpu().numpy())
            all_preds.append(probs.detach().cpu().numpy())
            # 
            if (idx + 1) % 200 == 0 or (idx + 1) == len(tqdm_train_loader):
                tqdm_train_loader.set_postfix({
                    "train_loss": f"{running_loss / (idx + 1):.3f}",
                    # "train_auc": f"{batches_auc:.3f}",
                    # "train_auprc": f"{batches_auprc:.3f}"
                })

        all_labels = np.concatenate(all_labels, axis=0)
        all_preds = np.concatenate(all_preds, axis=0)

        # save training metrics
        try:
            train_auc_epoch = roc_auc_score(all_labels, all_preds,
                                          average='macro')
            train_auprc_epoch = average_precision_score(all_labels, all_preds,
                                                      average='macro')
        except ValueError:
            train_auc_epoch, train_auprc_epoch = 0.0, 0.0

        preds_binary = (all_preds >= 0.5).astype(int)
        train_acc_epoch = (preds_binary == all_labels).mean()

        train_loss_epoch = running_loss / len(tqdm_train_loader)
        training_history['train_loss'].append(train_loss_epoch)
        training_history['train_acc'].append(train_acc_epoch)
        training_history['train_auc'].append(train_auc_epoch)
        training_history['train_auprc'].append(train_auprc_epoch)
        training_history['lr'].append(epoch_last_lr)

        # validation
        tqdm_valid_loader = tqdm(valid_loader, ncols=100, desc=f"Validating:Epoch {epoch+1}/{num_epochs}", unit=" batch ",mininterval=10,leave=False)
        val_loss_epoch, val_acc_epoch,val_auc_epoch,val_auprc_epoch = validate_model(model, tqdm_valid_loader, criterion,device=device)
        training_history['val_loss'].append(val_loss_epoch)
        training_history['val_acc'].append(val_acc_epoch)
        training_history['val_auc'].append(val_auc_epoch)
        training_history['val_auprc'].append(val_auprc_epoch)
        # print
        print(
            f"Epoch {epoch+1}/{num_epochs}\n"
            f"Train Loss: {train_loss_epoch:.3f}\n"
            f"Train Acc: {train_acc_epoch:.3f}\n"
            f"Train AUC: {train_auc_epoch:.3f}\n"
            f"Train AUPRC: {train_auprc_epoch:.3f}\n"
            f"Valid Loss: {val_loss_epoch:.3f}\n"
            f"Valid Acc: {val_acc_epoch:.3f}\n"
            f"Valid AUC: {val_auc_epoch:.3f}\n"
            f"Valid AUPRC: {val_auprc_epoch:.3f}\n"
            f"lr: {epoch_last_lr:.5f}\n"
            f"curr_best_val_auprc: {best_val_auprc:.3f}"
        )
        save_training_history_to_csv(training_history,save_loc)
        # lr
        scheduler.step(epoch)
        # early stopping
        print("early stopping counter:", early_stopping_counter)
        if val_auprc_epoch > best_val_auprc:
            best_val_auprc = val_auprc_epoch
            early_stopping_counter = 0
            # save the model
            torch.save(model.state_dict(), save_loc + "/best_model.pth")
        else:
            early_stopping_counter += 1
            if early_stopping_counter >= early_stopping_patience:
                print("Early stopping")
                break
    return best_val_auprc


# optuna 
def make_objective(args):
    def objective(trial):
        auprc_ls=[]
        for cross_val_data in args.data_set:
            params = define_search_space(trial)
            #
            device = torch.device(
                args.device if torch.cuda.is_available() else "cpu")
            # BC
            if params["batch_correctness"]:
                batch_file_loc = args.input_loc + "/batch_info.txt"
                batch_file_df = pd.read_csv(batch_file_loc, sep="\t", header=0)
                batch_info = batch_file_df.to_numpy()
            else:
                batch_info =None
            # hyper-para
            model = DeepRloop_BC(input_length=args.input_seq_len,
                              num_targets=args.num_targets,
                              conv1_nus=args.conv1_nus,
                              ks1_len=args.ks1_len,
                              dropout=params["dropout_rate"],
                              hidden_dim=params["hidden_dim"],
                              bottleneck_dim=params["bottleneck_dim"],
                              batch_matrix=batch_info
                              )
            model = model.to(device)
            # optimizer
            if params["optimizer_type"] == "Adam":
                optimizer = optim.Adam(model.parameters(), lr=params["lr"],
                                       weight_decay=params["weight_decay"])
            elif params["optimizer_type"] == "AdamW":
                optimizer = optim.AdamW(model.parameters(), lr=params["lr"],
                                        weight_decay=params["weight_decay"])
            elif params["optimizer_type"] == "RMSProp":
                optimizer = optim.RMSprop(model.parameters(), lr=params["lr"],
                                          weight_decay=params["weight_decay"])

            # lr
            scheduler = CosineLRScheduler(optimizer, t_initial=params["t_initial"],
                                          lr_min=params["lr_min"],
                                          cycle_mul=1.0, cycle_decay=1.0,
                                          cycle_limit=2,
                                          warmup_t=params["warmup_t"],
                                          warmup_lr_init=params["warmup_lr_init"],
                                          warmup_prefix=False, t_in_epochs=True,
                                          noise_range_t=None, noise_pct=0.0,
                                          noise_std=1.0,
                                          noise_seed=42, k_decay=1.0,
                                          initialize=True)

            # loss
            if params["loss_type"] == "BCE":
                criterion = nn.BCELoss()
            elif params["loss_type"] == "Focal":
                criterion = FocalLoss(gamma=2, alpha=params["focal_alpha"],
                                      task_type='multi-label')
            #
            fa_file_loc = args.input_loc+ "/data_sets.fa"
            meta_loc = args.input_loc + "/data_sets_meta.txt"
            meta = read_meta(meta_loc)
            train_set = DeepDSBDataset(fa_file_loc, meta,
                                       data_set='dataset_' + str(cross_val_data),
                                       phase="train")
            #
            train_data = train_set.meta
            train_data = train_data[
                train_data['dataset_' + str(cross_val_data)] == 'train']
            target_columns = [col for col in train_data if
                              col.startswith(('SRP', 'ERP'))]
            label_matrix = train_data[target_columns].values
            sampler, _ = make_weighted_sampler(label_matrix, power=params["power"],zero_sample_ratio=params["zero_sample_ratio"])
            #
            train_loader = DataLoader(train_set, batch_size=params["batch_size"],
                                      shuffle=False,  # 640
                                      drop_last=False,
                                      num_workers=0,
                                      persistent_workers=False,
                                      prefetch_factor=None,
                                      pin_memory=True,
                                      sampler=sampler)  #
            #
            val_set = DeepDSBDataset(fa_file_loc, meta,
                                     data_set='dataset_' + str(cross_val_data),
                                     phase="valid")  # 640
            valid_loader = DataLoader(val_set, batch_size=params["batch_size"],
                                      shuffle=False,
                                      drop_last=False,
                                      num_workers=0,
                                      persistent_workers=False,
                                      prefetch_factor=None,
                                      pin_memory=True)
            #
            model_save_loc = args.model_save_loc + '/trial_'+str(trial.number)+ '/cross_val_' + str(cross_val_data)
            # train
            best_val_auprc = train_model(model, train_loader, valid_loader, criterion,
                                       optimizer,
                                       scheduler, save_loc=model_save_loc,
                                       num_epochs=args.epochs,
                                       early_stopping_patience=args.patience,
                                       device=args.device)
            auprc_ls.append(best_val_auprc)
        best_val_auprc_avg = sum(auprc_ls) / len(auprc_ls)
        #
        del train_loader,valid_loader,model,optimizer,criterion
        torch.cuda.empty_cache()
        gc.collect()
        #
        return best_val_auprc_avg
    return objective


def main():
    def int_or_range_or_list(txt: str):
        txt = txt.strip()
        if '-' in txt:  
            start, end = map(int, txt.split('-'))
            if start > end:
                raise argparse.ArgumentTypeError('Start cannot be greater than end!')
            return list(range(start, end + 1))
        elif ',' in txt:  
            return [int(p) for p in txt.split(',')]
        else:  
            return [int(txt)]
    parser =argparse.ArgumentParser(description="Train the model")
    parser.add_argument("-e", "--epochs", type=int, default=1000, help="number of epochs")
    parser.add_argument("-p", "--patience", type=int, default=5, help="patience")
    parser.add_argument("-i","--input_loc",type=str,default='/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition1/')
    parser.add_argument("-m", "--model_save_loc",default='/media/user/hard_disk3/DeepRloop_proj/software/DeepRloop/saved_model/multi_tgts_optuna/',type=str)
    parser.add_argument("-s","--seed",type=int,default=2025,help="random seed")
    parser.add_argument("-d", "--data_set", type=int_or_range_or_list, default="1-3",help="select valid data set,from 1-21")
    parser.add_argument("-g", "--device", type=str, default="cuda:0",help="Select device")
    parser.add_argument("-b", "--batch_file", type=str, default=None,help="input batch file")
    parser.add_argument("-n", "--num_targets", type=int, default=36,help="num_targets")
    parser.add_argument("-l", "--input_seq_len", type=int, default=601, help="input_seq_len")
    parser.add_argument("-c", "--conv1_nus", type=int, default=400,help="conv1_nus")
    parser.add_argument("-k", "--ks1_len", type=int, default=5,help="conv1_kernel_size")
    #
    SAVE_INTERVAL=3
    args = parser.parse_args()
    recurrence(args.seed)
    study_name="optuna_the_deeprloop"
    storage = f"sqlite:///{os.path.join(args.model_save_loc, 'db.sqlite3')}"
    study = optuna.create_study(study_name=study_name,storage=storage,direction="maximize",load_if_exists=True,sampler=optuna.samplers.TPESampler(multivariate=True,group=True),pruner=optuna.pruners.MedianPruner())
    study.optimize(make_objective(args), n_trials=1000,callbacks=[partial(save_importance_callback, SAVE_INTERVAL=SAVE_INTERVAL, optuna_out_dir=args.model_save_loc)])

    print("Best trial:")
    print(study.best_trial.params)

    # save the record
    save_importance_callback(study=study, trial=study.best_trial,optuna_out_dir=args.model_save_loc,force_save=True,SAVE_INTERVAL=SAVE_INTERVAL)
    print("Final parameter importance saved.")

if __name__ == "__main__":
    main()
