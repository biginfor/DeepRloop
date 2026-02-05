black_loc='/home/user/exten_data/DSB/DSB_datasets/black_list/'
centromere_region=${black_loc}centromere_hg38.bed
telomere_region=${black_loc}telomere_hg38.bed
encode_black_list=${black_loc}Problematic_Regions/Problematic_Regions_ENCODE_Blacklist.bed
grc_exc_region=${black_loc}Problematic_Regions/Problematic_Regions_GRC_Exclusions.bed
ucsc_unusual_region=${black_loc}Problematic_Regions/Problematic_Regions_UCSC_Unusual_Regions.bed
cat <(cut -f1-3 ${centromere_region}) \
    <(cut -f1-3 ${telomere_region}) \
    <(cut -f1-3 ${encode_black_list}) \
    <(cut -f1-3 ${grc_exc_region}) \
    <(cut -f1-3 ${ucsc_unusual_region}) \
| sort -k1,1 -k2,2n | bedtools merge -i - > ./all_problematic_regions.bed
