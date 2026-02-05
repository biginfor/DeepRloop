out_dir="/media/user/hard_disk3/DeepRloop_proj/Preprocessing/DeepRloop_rawpeak/rlpipes_out_Ind_test_condition1/"
sample_meta="/media/user/hard_disk3/DeepRloop_proj/Preprocessing/samples_meta_Ind_test/samples_meta_Ind_test_condition1.csv"
mkdir -p ${out_dir}
# RLPipes build  ${out_dir} ${sample_meta}
RLPipes check -s "{'use_conda': False,'conda_frontend':'conda'}" -t 32 --bwamem2  --macs3 --noexp --noreport ${out_dir}
RLPipes run -s "{'use_conda': False,'conda_frontend':'conda'}" -t 32 --bwamem2  --macs3 --noexp --noreport ${out_dir} > ./${mode}.log 2>&1 
