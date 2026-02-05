#/bin/bash
rloop_seq_modes=("DRIP" "DRIPc" "DRIPc-HBD" "DRNA" "MapR" "qDRIP" "R-ChIP" "RDIP" "RLCnT-HBD" "RLCnT-S96" "RNH-CnR" "RR-ChIP" "sDRIP" "ssDRIP") 

for mode in "${rloop_seq_modes[@]}";do
    echo "Processing mode ${mode}"
    out_dir="/media/user/hard_disk3/DeepRloop_proj/Preprocessing/DeepRloop_rawpeak/rlpipes_out_bk/${mode}/"
    sample_meta="/media/user/hard_disk3/DeepRloop_proj/Preprocessing/samples_meta/${mode}_samples.csv"
    mkdir -p ${out_dir}
    #RLPipes build  ${out_dir} ${sample_meta}
    RLPipes check -s "{'use_conda': False,'conda_frontend':'conda'}" -t 32 --bwamem2  --macs3 --noexp --noreport ${out_dir}
    RLPipes run -s "{'use_conda': False,'conda_frontend':'conda'}" -t 32 --bwamem2  --macs3 --noexp --noreport ${out_dir} > ./rlpipes_bk_update/${mode}.log 2>&1 
    wait
    echo "done!"
done
