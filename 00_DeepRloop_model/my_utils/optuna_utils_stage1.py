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

    # model structure
    # input_seq_len = trial.suggest_categorical("input_seq_len", [301,601,1201,2401,4801]) #
    conv1_out_channels = trial.suggest_int("conv1_out_channels", 200, 400, step=100)
    conv1_kernel_size = trial.suggest_int("conv1_kernel_size", 5,20)

    return {
        #"input_seq_len": input_seq_len,
        "conv1_out_channels": conv1_out_channels,
        "conv1_kernel_size": conv1_kernel_size,
    }


def save_importance_callback(study, trial,SAVE_INTERVAL,optuna_out_dir,force_save=False):
    if len(study.trials) < 2:
        return
    if not force_save and trial.number % SAVE_INTERVAL != 0:
        return

    # Importance of Parameters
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