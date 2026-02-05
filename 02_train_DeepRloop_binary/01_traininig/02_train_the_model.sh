#!/bin/bash
clean_data_loc='/home/user/workdir/DeepRloop_proj/Rloop_datasets/601bps/'
out_dir="/home/user/workdir/DeepRloop_proj/Rloop_bina_class/single_tgts/"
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
    python /path_to/Train_the_model.py -i "${in_dir}" -o "${model_out_dir}" -d "${val_data}" -b "${batch_size}" -w 601 -p 10
    fi
    done
done

