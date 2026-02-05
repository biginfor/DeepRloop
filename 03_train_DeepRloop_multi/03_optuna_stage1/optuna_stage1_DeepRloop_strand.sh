python ./optuna_stage1_DeepRloop_strand.py \
        -e 500 -p 7 \
        -i /disk1/jiapl_group/user/clean_data_v4/condition1/1201bps_0.8/ \
        -l 1e-3 \
        -m /disk1/jiapl_group/user/stage1_save/condition1/ \
        -s 2025 -d "1-3" -g "cuda:0" -b 512 -n 27
