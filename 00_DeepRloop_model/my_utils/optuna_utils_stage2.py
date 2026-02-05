import os
import optuna
from optuna.visualization.matplotlib import plot_param_importances
from optuna.importance import get_param_importances
import matplotlib as mpl
import matplotlib.pyplot as plt
mpl.rcParams['pdf.fonttype'] = 42
mpl.rcParams['ps.fonttype'] = 42
mpl.rcParams['svg.fonttype'] = 'none'

def define_search_space(trial):
    # 1. optimizer
    optimizer_type = trial.suggest_categorical("optimizer_type", ["Adam", "AdamW", "RMSProp"])
    if optimizer_type == "Adam":
        lr = trial.suggest_float("learning_rate", 1e-5, 1e-3, log=True)
    elif optimizer_type == "AdamW":
        lr = trial.suggest_float("learning_rate", 1e-6, 1e-4, log=True)
    else:  # RMSProp
        lr = trial.suggest_float("learning_rate", 5e-5, 5e-3, log=True)

    # 2. CosineLR 
    t_initial = trial.suggest_int("t_initial", 10, 20)
    lr_min = trial.suggest_float("lr_min", lr/10, lr,log=True)
    warmup_lr_init = trial.suggest_float("warmup_lr_init", lr * 1e-3, lr * 1e-2,log=True)
    warmup_t = trial.suggest_int("warmup_t", 1, 5)

    # 3. BS
    batch_size = trial.suggest_categorical("batch_size", [128,256,512] )

    # 4. regularization
    dropout_rate = trial.suggest_float("dropout_rate", 0.1, 0.4)
    weight_decay = trial.suggest_float("weight_decay", 1e-6, 1e-4, log=True)

    # 5. model structure
    hidden_dim = trial.suggest_int("hidden_dim", 1024, 2048, step=512)
    bottleneck_dim = trial.suggest_int("bottleneck_dim", hidden_dim//8,hidden_dim//2, step=hidden_dim//8)

    # 6. loss function
    loss_type = trial.suggest_categorical("loss_type", ["BCE", "Focal"])
    if loss_type == "Focal":
        focal_alpha = trial.suggest_float("focal_alpha", 0.90, 0.99)
    else:
        focal_alpha = None

    # 7. batch correction
    batch_correctness = trial.suggest_categorical("batch_correctness", [True, False])

    # 8. sample balancing
    power=trial.suggest_float("power", 0, 0.5)
    zero_sample_ratio=trial.suggest_float("zero_sample_ratio", 0, 0.5)

    return {
        "optimizer_type": optimizer_type,
        "lr": lr,
        "weight_decay": weight_decay,
        "t_initial": t_initial,
        "lr_min": lr_min,
        "warmup_lr_init": warmup_lr_init,
        "warmup_t": warmup_t,
        "batch_size": batch_size,
        "dropout_rate": dropout_rate,
        "hidden_dim": hidden_dim,
        "loss_type": loss_type,
        "focal_alpha": focal_alpha,
        "bottleneck_dim": bottleneck_dim,
        "batch_correctness":batch_correctness,
        "power": power,
        "zero_sample_ratio": zero_sample_ratio
    }


def save_importance_callback(study, trial,SAVE_INTERVAL,optuna_out_dir,force_save=False):
    if len(study.trials) < 2:
        return
    if not force_save and trial.number % SAVE_INTERVAL != 0:
        return

    # importance of Parameters
    importances = get_param_importances(study)

    # save record
    csv_path = os.path.join(optuna_out_dir, "param_importances.csv")
    with open(csv_path, "w") as f:
        f.write("param,importance\n")
        for k, v in importances.items():
            f.write(f"{k},{v}\n")

    # save plot
    fig = plot_param_importances(study)
    plt.savefig(os.path.join(optuna_out_dir, "param_importances.pdf"), bbox_inches="tight")
    print(f" Saved parameter importance at trial #{trial.number}")