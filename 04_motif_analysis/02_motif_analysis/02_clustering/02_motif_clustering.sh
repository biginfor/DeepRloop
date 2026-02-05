# sudo docker images
# host path
IN_DIR=/media/user/hard_disk3/DeepRloop_proj/down_ana/motif_clustering/motif_memes/merged_memes/
OUT_DIR=/media/user/hard_disk3/DeepRloop_proj/down_ana/motif_clustering/clustering_res/merged_memes/

# run
sudo docker run --rm \
    --user root \
    -v "$IN_DIR":/data/in \
    -v "$OUT_DIR":/data/out \
    biocontainers/rsat:2025-03-26_cv1 \
    matrix-clustering \
      -v 2 \
      -matrix_file_table /data/in/merged_memes.tab \
      -hclust_method average \
      -calc sum \
      -title "model1_clusters" \
      -label_motif name \
      -metric_build_tree Ncor \
      -lth w 5 -lth cor 0.7 -lth Ncor 0.4 \
      -label_in_tree name \
      -quick -return json \
      -o /data/out/merged_memes_clusters
      
su - root
chmod -R 777 /media/user/hard_disk3/DeepRloop_proj/down_ana/motif_clustering/clustering_res/merged_memes/
