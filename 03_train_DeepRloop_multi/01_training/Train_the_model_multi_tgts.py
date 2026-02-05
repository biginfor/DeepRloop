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
            if (idx + 1) % 10 == 0 or (idx + 1) == len(tqdm_loader):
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
    best_val_auprc=0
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
            if (idx + 1) % 10 == 0 or (idx + 1) == len(tqdm_train_loader):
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
            torch.save(model.state_dict(),save_loc+"/best_model.pth")
        else:
            early_stopping_counter += 1
            if early_stopping_counter >= early_stopping_patience:
                print("Early stopping")
                break

def main():
    parser =argparse.ArgumentParser(description="Train the model")
    parser.add_argument("-e", "--epochs", type=int, default=2000, help="number of epochs")
    parser.add_argument("-b", "--batch_size", type=int, default=256, help="batch size")
    parser.add_argument("-l", "--learning_rate", type=float, default=5e-4, help="learning rate")
    parser.add_argument("-p", "--patience", type=int, default=7, help="patience")
    parser.add_argument("-i","--input_loc",type=str,default="/media/user/hard_disk3/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition1/merging_ratio_0.8/601bps/")
    parser.add_argument("-o","--save_loc",type=str,default="/media/user/hard_disk3/DeepRloop_proj/software/DeepRloop/saved_model/multi_tgts_demo/")
    parser.add_argument("-s","--seed",type=int,default=2025,help="random seed")
    parser.add_argument("-w","--width",type=int,default=601,help="input seq length")
    parser.add_argument("-d", "--data_set", type=int, default=1,help="select valid data set,from 1-21")
    parser.add_argument("-n", "--num_targets", type=int, default=27,help="num_targets")

    #
    args = parser.parse_args()
    #
    recurrence(args.seed)
    fa_file_loc = args.input_loc+"/data_sets.fa"
    meta_loc = args.input_loc+"/data_sets_meta.txt"
    meta = read_meta(meta_loc)
    train_set = DeepDSBDataset(fa_file_loc, meta,data_set='dataset_'+str(args.data_set), phase="train")
    #
    train_data = train_set.meta
    train_data = train_data[train_data['dataset_'+str(args.data_set)]=='train']
    target_columns = [col for col in train_data if col.startswith(('SRP', 'ERP'))]
    label_matrix = train_data[target_columns].values
    sampler, _ = make_weighted_sampler(label_matrix, power=0.3,zero_sample_ratio=0)
    #
    train_loader = DataLoader(train_set, batch_size=args.batch_size, shuffle=False, #640
                              drop_last=False,
                              num_workers=4,
                              sampler=sampler,
                              persistent_workers=True,
                              prefetch_factor=1)  #
    val_set = DeepDSBDataset(fa_file_loc,meta, data_set='dataset_'+str(args.data_set),phase="valid") #640
    valid_loader = DataLoader(val_set, batch_size=args.batch_size, shuffle=False,
                              drop_last=False,
                              num_workers=4,
                              persistent_workers=True,
                              prefetch_factor=1)
    #
    device = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")
    model = DeepRloop_BC(input_length=args.width,num_targets=args.num_targets)
    model = model.to(device)
    criterion = nn.BCELoss()
    optimizer = optim.Adam(model.parameters(), lr=args.learning_rate,weight_decay=0) 
    # lr
    scheduler = CosineLRScheduler(optimizer, t_initial=15, lr_min=1e-5, 
                                  cycle_mul=1.0, cycle_decay=1.0, cycle_limit=2, 
                                  warmup_t=5, warmup_lr_init=1e-4, 
                                  warmup_prefix=False, t_in_epochs=True,
                                  noise_range_t=None, noise_pct=0.0, 
                                  noise_std=1.0, 
                                  noise_seed=42, k_decay=1.0, initialize=True) 
    # train
    train_model(model, train_loader, valid_loader, criterion, optimizer,
                scheduler, save_loc=args.save_loc,num_epochs=args.epochs,early_stopping_patience=args.patience)

if __name__ == "__main__":
    main()

