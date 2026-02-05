rloop_seq_modes=("DRIPc-HBD" "DRIPc" "MapR" "qDRIP" "RDIP" "RLCnT-HBD" "RLCnT-S96" "RR-ChIP" "sDRIP" "ssDRIP" "RNH-CnR" "DRIP" "R-ChIP" "DRNA")
# non_strand_mode=("DRIP" "DRNA" "MapR" "RNH-CnR")
script="/home/user/exten_data/DSB/DSB_datasets/Preprocessing/ATAC_IterativeOverlapPeakMerging/createIterativeOverlapPeakSet.R"
blacklist="/home/user/exten_data/DSB/DSB_datasets/black_list/all_problematic_regions.bed"
#
for mode in "${rloop_seq_modes[@]}";do
    case "$mode" in
        DRIP|DRNA|MapR|RNH-CnR)          
            echo "non-strand-spe mode, do not comb together"
            peak_types=("broad_all" "narrow_all")
            ;;
        *)
            echo "strand-spe mode, comb together"
            peak_types=("broad_all" "broad_minus" "broad_plus" "narrow_all" "narrow_minus" "narrow_plus")
            ;;
    esac
#
    metadata="/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/each_mode/"${mode}"/"${mode}"_sample_meta.txt"
    peak_widths=(151 301 601 1201 2401 4801)
    for width in "${peak_widths[@]}"; do
        for peak_type in "${peak_types[@]}"; do
            summit_loc="/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/each_mode/"${mode}"/peak_summit_dir/${peak_type}/"
            extend=$(( (width - 1) / 2 ))
            
            outdir="/media/user/hard_disk3/DeepRloop_proj/Preprocessing/peak_merging/each_mode/"${mode}"/merged_peaks/${peak_type}/merged_peaks_${width}bps"
            mkdir -p ${outdir}
            if [ -d "$outdir" ] && [ -n "$(ls -A "$outdir" 2>/dev/null)" ];then
              echo "peak merging has been done!!"
            else
              echo "merging peaks with the width of ${width}bps with the peak_type of ${peak_type} with the mode of "${mode}"!"
                Rscript ${script} \
                  --metadata ${metadata} \
                  --macs2dir ${summit_loc} \
                  --outdir ${outdir} \
                  --suffix _summits.bed \
                  --blacklist ${blacklist} \
                  --genome hg38 \
                  --spm 5 \
                  --rule "(n+1)/2" \
                  --extend ${extend}
            fi
        done
      done
    ###
done
echo "All Rscript jobs completed."
