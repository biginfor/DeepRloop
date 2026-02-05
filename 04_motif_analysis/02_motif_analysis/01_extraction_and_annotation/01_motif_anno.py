import os.path
import warnings
import numpy as np
import subprocess
import sys
import pandas as pd
import os

# weblogo param
weblogo_opts = '-X YES -Y YES --errorbars YES --fineprint ""'
weblogo_opts += ' -C "#CB2026" A A'
weblogo_opts += ' -C "#34459C" C C'
weblogo_opts += ' -C "#FBB116" G G'
weblogo_opts += ' -C "#0C8040" T T'

def meme_intro(meme_file, seqs):
    ''' Open MEME motif format file and print intro
    Attrs:
        meme_file (str) : filename
        seqs [str] : list of strings for obtaining background freqs
    Returns:
        mem_out : open MEME file
    '''
    nts = {'A':0, 'C':1, 'G':2, 'T':3}

    # count
    nt_counts = [1]*4
    for i in range(len(seqs)):
        for nt in seqs[i]:
            try:
                nt_counts[nts[nt]] += 1
            except KeyError:
                pass

    # normalize
    nt_sum = float(sum(nt_counts))
    nt_freqs = [nt_counts[i]/nt_sum for i in range(4)]

    # open file for writing
    meme_out = open(meme_file, 'w')

    # print intro material
    print('MEME version 5.0.5', file=meme_out)
    print('', file=meme_out)
    print('ALPHABET= ACGT', file=meme_out)
    print('', file=meme_out)
    print('Background letter frequencies:', file=meme_out)
    print(f'A {nt_freqs[0]:.4f} C {nt_freqs[1]:.4f} G {nt_freqs[2]:.4f} T {nt_freqs[3]:.4f}', file=meme_out)
    print('', file=meme_out)

def meme_add(meme_out, f, filter_pwm, nsites, trim_filters=True):
    ''' Print a filter to the growing MEME file
    Attrs:
        meme_out : open file
        f (int) : filter index #
        filter_pwm (array) : filter PWM array
        nsites (int) : number of filter sites
    '''
    if not trim_filters:
        ic_start = 0 #
        ic_end = filter_pwm.shape[0]-1 #18
    else:
        ic_t = 0.2

        # trim PWM of uninformative prefix
        ic_start = 0
        while ic_start < filter_pwm.shape[0] and info_content(filter_pwm[ic_start:ic_start+1]) < ic_t:
            ic_start += 1

        # trim PWM of uninformative suffix
        ic_end = filter_pwm.shape[0]-1
        while ic_end >= 0 and info_content(filter_pwm[ic_end:ic_end+1]) < ic_t:
            ic_end -= 1
    if ic_start < ic_end:
        with open(meme_out, 'a') as meme_file:
            print('MOTIF filter%d' % f, file=meme_file)
            print('letter-probability matrix: alength= 4 w= %d nsites= %d E= 0' % (ic_end-ic_start+1, nsites), file=meme_file)
            for i in range(ic_start, ic_end+1):#0 , 19
                print('%.4f %.4f %.4f %.4f' % tuple(filter_pwm[i]), file=meme_file) #trouble
            print('', file=meme_file)


def make_filter_pwm(filter_fasta):
    ''' Make a PWM for this filter from its top hits '''

    nts = {'A':0, 'C':1, 'G':2, 'T':3}
    pwm_counts = []
    nsites = 4
    for line in open(filter_fasta):
        if line[0] != '>':
            seq = line.rstrip()
            nsites += 1
            if len(pwm_counts) == 0:
                # initialize with the length
                for i in range(len(seq)):
                    pwm_counts.append(np.array([1.0]*4))

            # count
            for i in range(len(seq)):
                try:
                    pwm_counts[i][nts[seq[i]]] += 1
                except KeyError:
                    pwm_counts[i] += np.array([0.25]*4)

    # normalize
    pwm_freqs = []
    for i in range(len(pwm_counts)):
        pwm_freqs.append([pwm_counts[i][j]/float(nsites) for j in range(4)])

    return np.array(pwm_freqs), nsites-4

def plot_filter_logo(filter_outs, filter_size, seqs, out_prefix, raw_t=0, maxpct_t=None):
    if maxpct_t:
        all_outs = np.ravel(filter_outs)
        all_outs_mean = all_outs.mean()
        all_outs_norm = all_outs - all_outs_mean
        raw_t = maxpct_t * all_outs_norm.max() + all_outs_mean

    pad_side = (filter_size - 1) // 2

    filter_fasta_out = open('%s.fa' % out_prefix, 'w')
    filter_count = 0
    for i in range(filter_outs.shape[0]):
        for j in range(pad_side, filter_outs.shape[1]-pad_side):
            if filter_outs[i, j] > raw_t:
                js = j - pad_side
                kmer = seqs[i][js:js+filter_size]
                print('>%d_%d' % (i, j), file=filter_fasta_out)
                print(kmer, file=filter_fasta_out)
                filter_count += 1
    filter_fasta_out.close()
    #print(filter_count)
    # make weblogo
    if filter_count > 0:
        weblogo_cmd = 'weblogo {} < {}.fa > {}.eps'.format(weblogo_opts, out_prefix, out_prefix)
        return_code= subprocess.call(weblogo_cmd, shell=True)
        if return_code !=0:
            warnings.warn('weblogo does not work!')
            os.remove('{}.eps'.format(out_prefix))

def info_content(pwm, transpose=False, bg_gc=0.415):

    pseudoc = 1e-9

    if transpose:
        pwm = np.transpose(pwm)

    bg_pwm = [1-bg_gc, bg_gc, bg_gc, 1-bg_gc]

    ic = 0
    for i in range(pwm.shape[0]):
        for j in range(4):
            ic += -bg_pwm[j]*np.log2(bg_pwm[j]) + pwm[i][j]*np.log2(pseudoc+pwm[i][j])
    return ic


def vecs2dna(seq_vecs):
    ''' vecs2dna

    Input:
        seq_vecs:
    Output:
        seqs
    '''

    # possibly reshape
    if len(seq_vecs.shape) == 2:
        seq_vecs = np.reshape(seq_vecs, (seq_vecs.shape[0], 4, -1))
    elif len(seq_vecs.shape) == 4:
        seq_vecs = np.reshape(seq_vecs, (seq_vecs.shape[0], 4, -1))

    seqs = []
    for i in range(seq_vecs.shape[0]):
        seq_list = [''] * seq_vecs.shape[2]
        for j in range(seq_vecs.shape[2]):
            if seq_vecs[i, 0, j] == 1:
                seq_list[j] = 'A'
            elif seq_vecs[i, 1, j] == 1:
                seq_list[j] = 'C'
            elif seq_vecs[i, 2, j] == 1:
                seq_list[j] = 'G'
            elif seq_vecs[i, 3, j] == 1:
                seq_list[j] = 'T'
            elif seq_vecs[i, :, j].sum() == 1:
                seq_list[j] = 'N'
            else:
                print('Malformed position vector: ', seq_vecs[i, :, j],
                      'for sequence %d position %d' % (i, j),
                      file=sys.stderr)
        seqs.append(''.join(seq_list))
    return seqs


def motif_anno(filter_outs, weights, seqs_bool,out_dir,motif_db):
    out_dir=out_dir+'/motif_annotation/'
    if not os.path.exists(out_dir):
        os.mkdir(out_dir)
    os.makedirs(out_dir + 'motifs/',exist_ok=True)
    conv1_weights=weights['conv1.weight'].cpu()
    num_filters = conv1_weights.shape[0]
    filter_size = conv1_weights.shape[2]
    filters_ic = []
    seqs= vecs2dna(seqs_bool)
    meme_intro(meme_file="{}/motifs/filters_meme.txt".format(out_dir), seqs=seqs)
    meme_out = "{}/motifs/filters_meme.txt".format(out_dir)
    for f in range(0, num_filters):
        print('Filter {}'.format(f))
        plot_filter_logo(filter_outs[:, f, :], filter_size, seqs,
                         f"{out_dir}motifs/filter{f}_logo", maxpct_t=0.5)
        FA_file=f"{out_dir}motifs/filter{f}_logo.fa"
        filter_pwm, nsites = make_filter_pwm(FA_file)
        if os.path.getsize(FA_file)==0:
            os.remove(FA_file)
        if nsites < 10:
            filters_ic.append(0)
        else:
            filters_ic.append(info_content(filter_pwm))
            meme_add(meme_out, f, filter_pwm, nsites//1000, True)
    ic_df = pd.DataFrame({
        'info_content': filters_ic
    }, index=[f'filter_{i}' for i in range(len(filters_ic))])
    ic_df.to_csv(os.path.join(out_dir,'filters_ic.csv'), index=True)
    tomtom_cmd = 'conda run -n MEME tomtom -dist pearson -thresh 0.5 -oc {}/tomtom {}/motifs/filters_meme.txt {}'.format(out_dir, out_dir,motif_db)
    tomtom_ret_code = subprocess.call(tomtom_cmd, shell=True)
    if tomtom_ret_code !=0:
        warnings.warn('tomtom did not run successfully!')