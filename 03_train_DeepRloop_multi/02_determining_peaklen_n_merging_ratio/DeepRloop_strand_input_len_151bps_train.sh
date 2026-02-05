#!/bin/bash
# Please change the -w parameter to test
clean_data_loc='/disk1/jiapl_group/user/clean_data_v4/condition1/151bps/'
out_dir="/disk1/jiapl_group/user/DeepRloop_output/condition1/151bps/"
batch_size=256
#
for dataset in "${clean_data_loc}"/*/;do
    for val_data in {1..6};do
        if [ -d "${dataset}" ]; then
            in_dir=${clean_data_loc}"$(basename "${dataset}")"
            model_out_dir=${out_dir}"$(basename "${dataset}")/val_data${val_data}/"
            echo "in_loc: ${in_dir}"
            echo "out_loc: ${model_out_dir}"
        if [ -f "${model_out_dir}"/training_history.csv ];then
            echo "model out is in ${model_out_dir}, passing!"
            continue
        fi
        echo "processing $(basename "${dataset}") with val_data ${val_data}  and bs with ${batch_size}"
    python Train_the_model_multi_tgts.py -i "${in_dir}" -o "${model_out_dir}" -d "${val_data}" -b "${batch_size}" -w 151 -p 10 -n 27
    fi
    done
done