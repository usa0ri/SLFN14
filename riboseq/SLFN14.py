from pathlib import Path, PosixPath
import pandas as pd
import numpy as np
import json
from tqdm import tqdm
import gzip

from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties

import myRiboSeq.myRiboBin as mybin
import myRiboSeq.myUtil as my
import myRiboSeq.myRef as myref

color_frame = my.color_frame
color_region = my.color_region
codon_table = my.codon2aa_table

font_path = '/usr/share/fonts/truetype/msttcorefonts/Arial.ttf'
font_prop = FontProperties(fname=font_path)
plt.rcParams['font.family'] = font_prop.get_name()


def aggregation_ribo_close(
    save_dir:PosixPath,
    load_dir:PosixPath,
    plot_range_start:tuple,
    plot_range_stop:tuple,
    smpls:list,
    ref:myref.Ref,
    suffix='',
    offset=15,
    args=my.default_args,
    start_stop_annot = {'start':3,'stop':0},
    alignment='5',
    ):

    save_dir = save_dir / 'aggregation_plots_close'
    
    args = my._parse_args(args)

    if not save_dir.exists():
        save_dir.mkdir()
    save_dir = Path(save_dir)
    outfile_name = save_dir / (
        'aggregation_ribo_'
        f'start{plot_range_start[0]}-{plot_range_start[1]}_'
        f'stop{plot_range_stop[0]}-{plot_range_stop[1]}'
        f'_{suffix}'
    )
    with open(outfile_name.with_suffix('.json'), "w") as outfile: 
        json.dump(args, outfile)
    
    pos_peak = start_stop_annot
    
    xlim_now = {'start':plot_range_start,'stop':plot_range_stop}
    dict_xs = {};dict_ys = {};dict_cnt = {}
    for s in smpls:
        dict_xs[s] = {};dict_ys[s] = {}
        dict_cnt[s] = 0
        for base in ['start','stop']:
            dict_xs[s][base] = np.arange(xlim_now[base][0],xlim_now[base][1],dtype=int)
            dict_ys[s][base] = np.zeros(xlim_now[base][1]-xlim_now[base][0],dtype=float)

    for s in smpls:
        print(f'\naggregation plots for {s}...')
        
        obj = mybin.myBinRibo(
            data_dir=load_dir,
            smpl=s,
            sp=ref.sp,
            save_dir=load_dir
        )
        obj.decode()
        if (args['softclip5'] >= 0) or (args['softclip3'] >= 0):
            df_data,dict_tr = obj.make_df(tr_cnt_thres=-1,is_seq=True,is_cds=False,is_frame=False)
        else:
            df_data,dict_tr = obj.make_df(tr_cnt_thres=-1,is_seq=False,is_cds=False,is_frame=False)
        df_data.value_counts(['tr_id',f'dist{alignment}_start']).to_csv(save_dir / f'tr_dist5_start_counts_{s}.csv.gz')
        ###########################
        dict_tr,_ = my._filter_reads(
            dict_tr=dict_tr,
            args=args
        )
        ###########################
        xs = {};ys = {}
        for base in ['start','stop']:
            xs[base] = np.arange(xlim_now[base][0],xlim_now[base][1],dtype=int)
            ys[base] = np.zeros(xlim_now[base][1]-xlim_now[base][0],dtype=float)
        cnt = 0

        # normalized ribosome density
        for tr,reads in tqdm(dict_tr.items()):
            reads_orf = reads[ 
                (reads[f'dist{alignment}_start'] >= -12) * (reads[f'dist{alignment}_stop'] < -15)
            ][[f'dist{alignment}_start',f'dist{alignment}_stop']]
            n_reads_orf = len(reads_orf)
            if n_reads_orf < args['threshold_tr_count']:
                continue
            start_orf = (reads[f'cut{alignment}'] - reads[f'dist{alignment}_start']).iloc[0]
            end_orf = (reads[f'cut{alignment}'] - reads[f'dist{alignment}_stop']).iloc[0]
            len_orf = end_orf - start_orf

            reads[f'dist{alignment}_start'] += offset
            reads_start = (reads[f'dist{alignment}_start'].value_counts() / (n_reads_orf/len_orf)).to_dict()
            for k,v in reads_start.items():
                # if v > threshold_pos_count:
                #     print("hoge")
                if (k >= plot_range_start[0]) * (k < plot_range_start[1]):
                    ys['start'][ k - plot_range_start[0] ] += v
            
            reads[f'cut{alignment}'] += offset
            reads_stop = ((reads[f'cut{alignment}'] - end_orf).value_counts() / (n_reads_orf/len_orf)).to_dict()
            for k,v in reads_stop.items():
                # if v > threshold_pos_count:
                #     print("hoge")
                if (k >= plot_range_stop[0]) * (k < plot_range_stop[1]):
                    ys['stop'][ k - plot_range_stop[0] ] += v
            cnt += 1
        
        ys['start'] /= cnt
        ys['stop'] /= cnt
        xs['start'] = np.arange(plot_range_start[0],plot_range_start[1])
        xs['stop'] = np.arange(plot_range_stop[0],plot_range_stop[1])

        pd.DataFrame(ys['start'],index=xs['start'],columns=['start'])\
            .to_csv(save_dir / (outfile_name.name + '_start_' + s + '.csv.gz'))
        pd.DataFrame(ys['stop'],index=xs['stop'],columns=['stop'])\
            .to_csv(save_dir / (outfile_name.name + '_stop_' + s + '.csv.gz'))
        
        dict_xs[s] = xs
        dict_ys[s] = ys

    pdf = PdfPages(outfile_name.with_suffix(".pdf"))
    for s in smpls:
        xs = dict_xs[s]
        ys = dict_ys[s]
        fig,axs = plt.subplots(1,2,figsize=(4,1.5))
        
        for i,base in enumerate(["start","stop"]):
            axs[i].axvline(pos_peak[base],linestyle='dotted',color='k')
            axs[i].plot(xs[base],ys[base],color="#71797E")
            axs[i].set_xlim(xlim_now[base][0],xlim_now[base][1])
            axs[i].set_xticks(np.arange(xlim_now[base][0],xlim_now[base][1]+1,30))
            axs[i].set_xticklabels(np.arange(xlim_now[base][0],xlim_now[base][1]+1,30),fontsize=10)
            
        axs[0].set_ylabel("Mean read density",fontsize=10)
        
        for ax in axs.flatten():
            ax.spines['right'].set_visible(False)
            ax.spines['top'].set_visible(False)

        fig.suptitle(f'{s}',fontsize=10)
        fig.tight_layout()
        
        fig.savefig(pdf, format='pdf')
        plt.close('all')
    
    pdf.close()
    


def codon_occupancy(
    save_dir,
    load_dir,
    smpls,
    ref,
    fname,
    args=my.default_args,
    offset=15,
    is_filter_start_stop=True
):
    save_dir = save_dir / 'codon_occupancy'
    if not save_dir.exists():
        save_dir.mkdir()
    
    args = my._parse_args(args)
    
    if offset == 12:
        outfile_name = save_dir / ('Psite_'+fname)
    elif offset == 15:
        outfile_name = save_dir / ('Asite_'+fname)
    elif offset == 9:
        outfile_name = save_dir / ('Esite_'+fname)
    else:
        outfile_name = save_dir / (f'offset{offset}_'+fname)
    
    codon_occu_list = []
    for smpl in smpls:
        print(f'\ncalculating codon occupancy for {smpl}...')
        obj = mybin.myBinRibo(
            data_dir=ref.data_dir,
            smpl=smpl,
            sp=ref.sp,
            save_dir=load_dir
        )
        obj.decode()
        df_data,dict_tr = obj.make_df(tr_cnt_thres=-1)

        dict_tr,_ = my._filter_reads(
            dict_tr=dict_tr,
            args=args
        )

        codon_occu = {};aa_count = {}
        for aa in my.codon2aa_table.keys():
            codon_occu[aa] = 0;aa_count[aa] = 0

        for tr,reads in tqdm(dict_tr.items()):
            if is_filter_start_stop:
                reads = reads[ (reads['dist5_start']>=30)*(reads['dist5_stop']<-60) ]
            else:
                reads = reads[ (reads['dist5_start']>=-12)*(reads['dist5_stop']<-15) ]
            n_cds_reads = len(reads)

            if n_cds_reads < args['threshold_tr_count']:
                continue
            
            seq = ref.ref_cdna[tr][
                ref.annot.annot_dict[tr]["start"] : ref.annot.annot_dict[tr]["stop"]
            ]
            if len(seq)%3 != 0:
                seq = seq[:-(len(seq)%3)]

            count5 = (reads['dist5_start'] + offset).value_counts() / (n_cds_reads/len(seq))

            aa_seq = np.array(re.split('(...)',seq)[1::2])
            aa_uniq,cnt_aa_uniq = np.unique(aa_seq,return_counts=True)

            dat = np.zeros(len(seq))
            dat[count5.index] = count5.values
            occu_out = dat.reshape(-1,3).mean(axis=1)
            idx_ = np.array(occu_out>0)
            occu_out = occu_out[idx_]
            aa_seq_out = aa_seq[idx_]

            for aa,occu in zip(aa_seq_out,occu_out):
                codon_occu[aa] += occu
            for aa,cnt in zip(aa_uniq,cnt_aa_uniq):
                if 'N' in aa:
                    continue
                aa_count[aa] += cnt

        for aa in my.codon2aa_table.keys():
            if aa in ['TAA','TAG','TGA']:
                codon_occu.pop(aa,None)
            else:
                codon_occu[aa] /= aa_count[aa]
        
        codon_occu_list.append(codon_occu)
    
    df_merge = []
    for i,s in enumerate(smpls):
        df = pd.DataFrame().from_dict(codon_occu_list[i],orient='index',columns=[s])
        if len(df_merge) == 0:
            df_merge = df
        else:
            df_merge = pd.merge(df_merge,df,
                left_index=True,right_index=True,how='outer'
            )
    df_merge.to_csv(outfile_name.with_suffix('.csv.gz'))
     
def scatter_codon_occupancy(
    save_dir:PosixPath,
    load_path:PosixPath,
    pairs:list,
    ref:myref.Ref,
    codon_plots=[],
    colors='',
    is_annot=True,
    suffix=''
):
    save_dir = save_dir / 'codon_occupancy'

    df = pd.read_csv(load_path,index_col=0,header=0)
    stem = load_path.stem.split('.')[0]

    color_list = "#505050"
    
    outfile_name = save_dir / f'scatter_codon_occupancy_{stem}{suffix}.pdf'
    pdf = PdfPages(outfile_name)
    
    # scatter plots
    for i,pair in enumerate(pairs):
        fig, ax = plt.subplots(1,1,figsize=(3,3))
        ax.scatter( df[pair[1]], df[pair[0]], color=color_list )
        if is_annot:
            for txt in df.index:
                if txt in codon_plots:
                    ax.scatter( df.loc[txt,pair[1]], df.loc[txt,pair[0]], color="#ff0000" )
                    ax.annotate(txt,xy=(df.loc[txt,pair[1]], df.loc[txt,pair[0]]),fontsize=10,color="#ff0000")
                else:
                    ax.annotate(txt,xy=(df.loc[txt,pair[1]], df.loc[txt,pair[0]]),fontsize=10)
        # ax.text( df_ctl['occupancy'].values, df_ribo['occupancy'], codon_list ,transform=ax.transAxes)
        ax.set_xlabel(f'Codon occupancy ({pair[1]})',fontsize=10)
        ax.set_ylabel(f'Codon occupancy ({pair[0]})',fontsize=10)
        min_lim = np.amin([ax.get_xlim()[0],ax.get_ylim()[0]])
        max_lim = np.amax([ax.get_xlim()[1],ax.get_ylim()[1]])
        ax.set_xlim([min_lim,max_lim])
        ax.set_ylim([min_lim,max_lim])
        ax.tick_params(axis='both', labelsize=10)

        ax.spines['right'].set_visible(False)
        ax.spines['top'].set_visible(False)

        fig.tight_layout()
        # plt.show()
        fig.savefig(pdf,format='pdf')
        plt.close()
        
    pdf.close()



def codon_subsequence_shift(
    save_dir:PosixPath,
    load_dir:PosixPath,
    pair:list,
    ref:myref.Ref,
    fname:str,
    offset=15,
    ylim=[-.5,9],
    tr_exclude=[],
    output_codon=[],
    args=my.default_args
):
    save_dir = save_dir / 'codon_subsequence_shift'
    if not save_dir.exists():
        save_dir.mkdir()
    
    args = my._parse_args(args)
    
    if offset == 12:
        outfile_name = save_dir / ('Psite_'+fname)
    elif offset == 15:
        outfile_name = save_dir / ('Asite_'+fname)
    elif offset == 9:
        outfile_name = save_dir / ('Esite_'+fname)
    else:
        outfile_name = save_dir / (f'offset_{offset}_'+fname)
    
    if outfile_name.with_suffix('.csv.gz').exists():
        df_merge = pd.read_csv(outfile_name.with_suffix('.csv.gz'),index_col=[0,1],header=0)
    
    else:
        codon_occu_list = []
        for smpl in pair:
            print(f'\ncalculating codon subsequence shift for {smpl}...')
            obj = mybin.myBinRibo(
                data_dir=ref.data_dir,
                smpl=smpl,
                sp=ref.sp,
                save_dir=load_dir
            )
            obj.decode()
            if (args['softclip5']>=0) or (args['softclip3']>=0):
                df_data,dict_tr = obj.make_df(tr_cnt_thres=-1,is_seq=True)
            else:
                df_data,dict_tr = obj.make_df(tr_cnt_thres=-1)

            dict_tr,dict_norm_term = my._filter_reads(
                dict_tr=dict_tr,
                args=args
            )

            codon_occu = {};aa_count = {};n_gene = 0
            for aa in my.codon2aa_table.keys():
                codon_occu[aa] = 0;aa_count[aa] = 0
            
            if len(output_codon)>0:
                fout_codon = gzip.open(save_dir / (outfile_name.stem + '_' + smpl  + '_' + '-'.join(output_codon) + '.csv.gz'),'wt')
    

            for tr,reads in tqdm(dict_tr.items()):
                if tr in tr_exclude:
                    continue
                
                n_reads = len(reads)

                if n_reads < args['threshold_tr_count']:
                    continue
                
                seq = ref.ref_cdna[tr][
                    ref.annot.annot_dict[tr]["start"] : ref.annot.annot_dict[tr]["stop"]
                ]
                if len(seq)%3 != 0:
                    seq = seq[:-(len(seq)%3)]

                count5 = (reads['dist5_start'] + offset).value_counts() / n_reads
                # count5[ count5>1000 ] = 0
                count5 = count5[ (count5.index >= 3) * (count5.index < (ref.annot.annot_dict[tr]["cds_len"]-3)) ]

                aa_seq = np.array(re.split('(...)',seq)[1::2])
                aa_uniq,cnt_aa_uniq = np.unique(aa_seq,return_counts=True)

                dat = np.zeros(len(seq))
                dat[count5.index] = count5.values
                occu_out = dat.reshape(-1,3).mean(axis=1)
                idx_ = np.array(occu_out>0)
                occu_out = occu_out[idx_]
                aa_seq_out = aa_seq[idx_]

                for aa,occu in zip(aa_seq_out,occu_out):
                    codon_occu[aa] += occu
                for aa,cnt in zip(aa_uniq,cnt_aa_uniq):
                    if 'N' in aa:
                        continue
                    aa_count[aa] += cnt
                
                if len(output_codon)>0:
                    pos = np.where(idx_)[0]
                    for c in output_codon:
                        idx = aa_seq_out == c
                        
                        if np.any(idx):
                            for p,o in zip(pos[idx],occu_out[idx]):
                                fout_codon.write(f'{tr}\t{c}\t{p}\t{o}\n')
                
                n_gene += 1

            for aa in my.codon2aa_table.keys():
                if aa in ['TAA','TAG','TGA']:
                    codon_occu.pop(aa,None)
                else:
                    # codon_occu[aa] /= aa_count[aa]
                    codon_occu[aa] /= n_gene
            
            codon_occu_list.append(codon_occu)
        
        if len(output_codon)>0:
            fout_codon.close()
    
        df_merge = []
        for i,s in enumerate(pair):
            df = pd.DataFrame().from_dict(codon_occu_list[i],orient='index',columns=[s])
            if len(df_merge) == 0:
                df_merge = df
            else:
                df_merge = pd.merge(df_merge,df,
                    left_index=True,right_index=True,how='inner'
                )
        df_merge['shift'] = (df_merge[pair[0]] - df_merge[pair[1]]) / df_merge[pair[1]]
        df_merge = df_merge.loc[my.codon_order2,:]

        # multi-index
        df_merge.reset_index(drop=False,names=['codon'],inplace=True)
        df_merge['aa'] = [
            my.codon2aa_table[c]
            for c in df_merge['codon']
        ]
        df_merge.set_index(['aa','codon'],inplace=True)

        df_merge.to_csv(outfile_name.with_suffix('.csv.gz'))
    
    if len(output_codon)>0:
        df1 = pd.read_csv(save_dir / (outfile_name.stem + '_' + pair[0]  + '_' + '-'.join(output_codon) + '.csv.gz'),sep='\t',header=None)
        df2 = pd.read_csv(save_dir / (outfile_name.stem + '_' + pair[1]  + '_' + '-'.join(output_codon) + '.csv.gz'),sep='\t',header=None)
        df = pd.merge(df1,df2,
                 how='outer',suffixes=[f'_{s}' for s in pair],
                 left_index=True,right_index=True)
        df['ratio'] = df[f'3_{pair[0]}'] / df[f'3_{pair[1]}']
        df.to_csv(save_dir / (outfile_name.stem + '_' + pair[0] + '-' + pair[1]  + '_' + '-'.join(output_codon) + '.csv.gz'))
        
        print("hoge")

    pdf = PdfPages(outfile_name.with_suffix(".pdf"))
    fig,ax = plt.subplots(1,1,figsize=(8,2.5))
    fig.subplots_adjust(left=0.05,right=0.9,bottom=0.3)
    
    df_merge[['shift']].plot.bar(
        ax=ax,
        color='#515151'    
    )
    # ax.set_xticks(ax.get_xticks())
    # ax.set_xticklabels(codon_order,fontsize=10)
    labels = ['' for item in ax.get_xticklabels()]
    ax.set_xticklabels(labels)
    ax.set_xlabel('')
    ax.set_ylabel('Subsequence\nabundance shift')
    ax.get_legend().remove()
    plt.tick_params(
        axis='x',          # changes apply to the x-axis
        which='both',      # both major and minor ticks are affected
        bottom=False,      # ticks along the bottom edge are off
        top=False,         # ticks along the top edge are off
        labelbottom=False) # labels along the bottom edge are off
    

    ax.set_ylim(ylim[0],ylim[1])
    
    ax = my.label_group_bar_table(
        ax=ax,df=df_merge
    )

    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)

    ax.set_title(pair[0] + ' - ' + pair[1])

    plt.tight_layout()
    fig.savefig(pdf,format='pdf')
    fig.savefig(outfile_name.with_suffix(".png"),format='png',dpi=300)
    plt.close()
    pdf.close()

    print("hoge")

