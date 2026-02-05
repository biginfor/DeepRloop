python ./optuna_stage2.py \
        -e 500 -p 7 \
        -i /disk1/jiapl_group/user/clean_data_v4/condition3/merging_ratio_0.8/639bps/ \
        -m /disk1/jiapl_group/user/save_condition3/ \
        -s 2025 -d "1-3" -g "cuda:2" -n 36 -l 639 -c 400 -k 5