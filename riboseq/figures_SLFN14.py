
from pathlib import Path
import pandas as pd

cur_dir = Path(__file__)
save_dir = cur_dir.parent / "result/data_SLFN14"
if not save_dir.exists():
    save_dir.mkdir(parents=True)

from myRiboSeq import myPrepData

data_dir = save_dir / 'data20250715_ashley'

ref = myPrepData.prep_data(
    save_dir=data_dir,
    ref_dir = 'ref/Homo_sapiens_109_saori',
    data_dir=save_dir / 'bam',
    sp='hsa',
    is_return_ref =True
    )

data_dir = save_dir / 'data20250715_ashley'
smpls = ref.exp_metadata.df_metadata['sample_name'].values

from myRiboSeq import SLFN14

SLFN14.aggregation_ribo_close(
    save_dir=save_dir,
    load_dir=data_dir / 'prep_data',
    plot_range_start=(-30,60),
    plot_range_stop=(-60,30),
    smpls=smpls,
    ref=ref,
    args={
        'threshold_tr_count':2,
        'threshold_uniq_pos':2,
        'threshold_pos_count':1000
    },
    suffix='',
    offset=0
)

###############################

SLFN14.codon_occupancy(
    save_dir=save_dir,
    load_dir=data_dir / 'prep_data',
    smpls=smpls,
    ref=ref,
    fname='',
    args={
            'threshold_tr_count':2,
            'threshold_uniq_pos':2,
            'threshold_pos_count':1000
        },
    offset=15
)

pairs = [
    ('hSLFN14_WT_+Dox','hSLFN14_WT_-Dox'),
    ('hSLFN14_K219N_+Dox','hSLFN14_K219N_-Dox'),
    ]

for pair in pairs:
    SLFN14.codon_subsequence_shift(
        save_dir=save_dir,
        load_dir=data_dir / 'prep_data',
        pair=pair,
        fname='_'.join(pair),
        offset=15,
        ref=ref,
        tr_exclude=[],
        args={
            'threshold_tr_count':2,
            'threshold_uniq_pos':2,
            'threshold_pos_count':1000,
        },
        ylim=[-1,15]
    )


for pair in pairs:

    df = pd.read_csv(data_dir / 'codon_subsequence_shift' / f'Asite_{"_".join(pair)}.csv.gz',index_col=1,header=0)
    codons_annot = (df[df['shift'].abs() > 1]).index.tolist()

    SLFN14.scatter_codon_occupancy(
        save_dir=save_dir,
        load_path=data_dir / 'codon_occupancy' / 'Asite_.csv.gz',
        pairs=[pair],
        ref=ref,
        codon_plots=codons_annot,
        suffix=f'_{pair[0]}_vs_{pair[1]}',
    )


