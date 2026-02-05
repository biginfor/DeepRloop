python ./optuna_stage2.py \
        -e 500 -p 7 \
        -i /disk1/jiapl_group/user/clean_data_v4/condition1/1201bps_0.8/ \
        -m /disk1/jiapl_group/user/stage2_save/condition1/ \
        -s 2025 -d "1-3" -g "cuda:3" -n 27 -l 1201 -c 300 -k 9