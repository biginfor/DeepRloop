import argparse
from fileinput import filename
import torch
import torch.nn as nn
import torch.optim as optim
from torch.utils.data import DataLoader
import numpy as np
from my_utils.load_data_sets_multi_tgts import *
from DeepRloop  import *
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
def validate_model(model, tqdm_loader, criterion, scheduler,device):
    model.eval()
    running_loss = 0.0
    correct = 0
    total = 0
    valid_auc_total = 0
    valid_auprc_total = 0
    with torch.no_grad():
        for idx,(inputs, labels,loc) in enumerate(tqdm_loader):
            inputs, labels = inputs.to(device), labels.to(device)
            outputs = model(inputs)
            loss = criterion(outputs, labels)
            running_loss += loss.item()
            _, predicted = torch.max(outputs, 1)
            total += labels.size(0)
            correct += (predicted == labels).sum().item()
            #
            pred_prob = torch.softmax(outputs, dim=1)[:, 1].cpu().detach().numpy()
            #
            labels = labels.cpu().detach().numpy()
            predicted = predicted.cpu().detach().numpy()
            #
            valid_auprc = average_precision_score(labels, pred_prob)
            valid_auc_total += valid_auc
            valid_auprc_total += valid_auprc
            #
            tqdm_loader.set_postfix(
                {
                    "train_loss": f"{running_loss/(idx+1):.3f}",
                    "valid_auc": f"{valid_auc:.3f}",
                    "valid_acc": f"{correct / total:.3f}",
                    "valid_auprc": f"{valid_auprc:.3f}",
                }
            )
    val_loss = running_loss / len(tqdm_loader)
    val_accuracy = correct / total
    val_auc = valid_auc_total / len(tqdm_loader)
    val_auprc = valid_auprc_total / len(tqdm_loader)
    return val_loss, val_accuracy,val_auc,val_auprc

# save record
def save_training_history_to_csv(training_history,save_loc):
    filename=save_loc+"/training_history.csv"
    df = pd.DataFrame(training_history)
    df['Epoch'] = range(1, len(df) + 1)
    df = df[['Epoch', 'train_loss', 'train_acc','train_auc', 'val_loss', 'val_acc','val_auc','val_auprc','lr']]
    df.to_csv(filename, index=False)

# train
def train_model(model, train_loader, valid_loader, criterion, optimizer, scheduler,save_loc,num_epochs=20,early_stopping_patience=30,device='cuda:0'):
    early_stopping_counter=0
    # log training process
    training_history = {
        'train_loss': [],
        'train_acc': [],
        'train_auc': [],
        'val_loss': [],
        'val_acc': [],
        'val_auc': [],
        'val_auprc': [],
        'lr': []
    }
    if not os.path.exists(save_loc):
        os.makedirs(save_loc)
    best_val_auc=0
    model.train()
    for epoch in range(num_epochs):
        running_loss = 0.0
        train_correct = 0
        train_y_total = 0
        train_auc_total = 0
        tqdm_train_loader = tqdm(train_loader, ncols=100, desc=f"Training:Epoch {epoch+1}/{num_epochs}", unit=" batch ",mininterval=10,leave=False)
        epoch_last_lr = optimizer.state_dict()['param_groups'][0]['lr']
        for idx,(inputs, labels,loc) in enumerate(tqdm_train_loader):
            inputs, labels = inputs.to(device), labels.to(device)
            optimizer.zero_grad()
            outputs = model(inputs)
            loss = criterion(outputs, labels)
            loss.backward()
            optimizer.step()
            running_loss += loss.item()
            _, predicted = torch.max(outputs, 1)
            train_y_total += labels.size(0)
            train_correct += (predicted == labels).sum().item()
            #
            pred_prob = torch.softmax(outputs, dim=1)[:, 1].cpu().detach().numpy()
            auc_value = roc_auc_score(labels.cpu().detach().numpy(), pred_prob)
            train_auc_total += auc_value
            #
            tqdm_train_loader.set_postfix(
                {
                    "train_loss": f"{running_loss/(idx+1):.3f}",
                    "train_auc": f"{auc_value:.3f}",
                    "train_acc": f"{train_correct / train_y_total:.3f}",
                    "lr": f"{epoch_last_lr:.4f}"
                }
            )
        # save training metrics
        epoch_train_loss = running_loss / len(tqdm_train_loader)
        epoch_train_acc = train_correct / train_y_total
        epoch_train_auc = train_auc_total / len(tqdm_train_loader)
        training_history['train_loss'].append(epoch_train_loss)
        training_history['train_acc'].append(epoch_train_acc)
        training_history['train_auc'].append(epoch_train_auc)
        training_history['lr'].append(epoch_last_lr)
        # validation
        tqdm_valid_loader = tqdm(valid_loader, ncols=100, desc=f"Validating:Epoch {epoch+1}/{num_epochs}", unit=" batch ",mininterval=10,leave=False)
        epoch_valid_loss, epoch_valid_accuracy,epoch_valid_auc,epoch_valid_auprc = validate_model(model, tqdm_valid_loader, criterion,scheduler=scheduler,device=device)
        training_history['val_loss'].append(epoch_valid_loss)
        training_history['val_acc'].append(epoch_valid_accuracy)
        training_history['val_auc'].append(epoch_valid_auc)
        training_history['val_auprc'].append(epoch_valid_auprc)
        # print
        print(
            f"Epoch {epoch+1}/{num_epochs}\n"
            f"Train Loss: {epoch_train_loss:.3f}\n"
            f"Train Acc: {epoch_train_acc:.3f}\n"
            f"Train AUC: {epoch_train_auc:.3f}\n"
            f"Valid Loss: {epoch_valid_loss:.3f}\n"
            f"Valid Acc: {epoch_valid_accuracy:.3f}\n"
            f"Valid AUC: {epoch_valid_auc:.3f}\n"
            f"Valid AUPRC: {epoch_valid_auprc:.3f}\n"
            f"lr: {epoch_last_lr:.5f}\n"
            f"curr_best_val_auc: {best_val_auc:.3f}"
        )
        save_training_history_to_csv(training_history,save_loc)
        # lr 
        scheduler.step(epoch_valid_loss)
        # early stopping
        print("early stopping counter:", early_stopping_counter)
        if epoch_valid_auc > best_val_auc:
            best_val_auc = epoch_valid_auc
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
    parser.add_argument("-b", "--batch_size", type=int, default=10240, help="batch size")
    parser.add_argument("-l", "--learning_rate", type=float, default=1e-3, help="learning rate")
    parser.add_argument("-p", "--patience", type=int, default=10, help="weight decay")
    parser.add_argument("-i","--input_loc",type=str)
    parser.add_argument("-o","--save_loc",type=str)
    parser.add_argument("-s","--seed",type=int,default=2025,help="random seed")
    parser.add_argument("-w","--width",type=int,default=601,help="input seq length")
    parser.add_argument("-d", "--data_set", type=int, default=1,help="select valid data set,from 1-21")

    #
    args = parser.parse_args()
    #
    recurrence(args.seed)
    fa_file_loc = args.input_loc+"/data_sets.fa"
    meta_loc = args.input_loc+"/data_sets_meta.txt"
    meta = read_meta(meta_loc)
    train_set = DeepDSBDataset(fa_file_loc, meta,data_set='dataset_'+str(args.data_set), phase="train")
    train_loader = DataLoader(train_set, batch_size=args.batch_size, shuffle=True, #640
                              drop_last=False,
                              num_workers=4)  #
    val_set = DeepDSBDataset(fa_file_loc,meta, data_set='dataset_'+str(args.data_set),phase="valid") #640
    valid_loader = DataLoader(val_set, batch_size=args.batch_size, shuffle=True,
                              drop_last=False, num_workers=4)
    #
    device = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")
    model = SimpleCNN(input_length=args.width)
    model = model.to(device)
    criterion = nn.CrossEntropyLoss()
    optimizer = optim.Adam(model.parameters(), lr=args.learning_rate,weight_decay=0) 
    # lr
    scheduler = CosineLRScheduler(optimizer, t_initial=30, lr_min=1e-5, 
                                  cycle_mul=1.0, cycle_decay=1.0, cycle_limit=2, 
                                  warmup_t=5, warmup_lr_init=1e-6, 
                                  warmup_prefix=False, t_in_epochs=True,
                                  noise_range_t=None, noise_pct=0.0, 
                                  noise_std=1.0,
                                  noise_seed=42, k_decay=1.0, initialize=True) 
    # train
    train_model(model, train_loader, valid_loader, criterion, optimizer,
                scheduler, save_loc=args.save_loc,num_epochs=args.epochs,early_stopping_patience=args.patience)

if __name__ == "__main__":
    main()