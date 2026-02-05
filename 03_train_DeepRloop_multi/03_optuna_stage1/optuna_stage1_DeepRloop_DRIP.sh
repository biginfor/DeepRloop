python ./optuna_stage1_DeepRloop_DRIP.py \
        -e 500 -p 7 \
        -i /disk1/jiapl_group/user/DeepRloop_proj/Rloop_datasets/clean_data_v4/condition3/merging_ratio_0.8/ \
        -l 1e-3 \
        -m /disk1/jiapl_group/user/DeepRloop_proj/software/DeepRloop/saved_models/multi_tgts/optuna_stage1_condition3/ \
        -s 2025 -d "1-3" -g "cuda:0" -b 512 -n 36
