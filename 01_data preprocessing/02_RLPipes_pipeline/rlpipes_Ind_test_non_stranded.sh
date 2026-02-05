out_dir="/media/user/hard_disk3/DeepRloop_proj/Preprocessing/DeepRloop_rawpeak/rlpipes_out_Ind_test_condition2/"
sample_meta="/media/user/hard_disk3/DeepRloop_proj/Preprocessing/samples_meta_Ind_test/samples_meta_Ind_test_condition2.csv"
mkdir -p ${out_dir}
# RLPipes build  ${out_dir} ${sample_meta}
RLPipes check -s "{'use_conda': False,'conda_frontend':'conda'}" -t 16 --bwamem2  --macs3 --noexp --noreport ${out_dir}
RLPipes run -s "{'use_conda': False,'conda_frontend':'conda'}" -t 16 --bwamem2  --macs3 --noexp --noreport ${out_dir} > ./rlpipes_run_status_part2.log 2>&1 
wait
echo "Done!"
