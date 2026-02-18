import matplotlib.pyplot as plt
import matplotlib as mpl

mpl.style.use('ggplot')
# plt.style.use(['science'])

plt.rcParams['lines.linewidth']= 3
plt.rcParams['axes.facecolor']= 'white'
plt.rcParams['axes.edgecolor'] = 'black'
plt.rcParams['axes.labelcolor']= 'black'

plt.rcParams['xtick.color'] = 'black'
plt.rcParams['ytick.color']= 'black'

plt.rcParams['xtick.labelsize'] = 20
plt.rcParams['ytick.labelsize'] = 20
plt.rcParams['axes.labelsize'] = 24
plt.rcParams['axes.titlesize'] = 24


plt.rcParams['xtick.major.size'] = 8
plt.rcParams['ytick.major.size'] = 8


plt.rcParams['text.usetex'] = False

plt.rcParams['axes.labelpad'] = 8
plt.rcParams['axes.linewidth'] = 2

mpl.rcParams['axes.spines.right'] = False
mpl.rcParams['axes.spines.top'] = False
# mpl.rcParams['figure.dpi'] = 300
mpl.rc('font', family='sans-serif') 
mpl.rc('font', serif='Helvetica') 

colors = ['#66CCEE', '#EE6677', '#228833', '#CCBB44', '#4477AA', '#AA3377', '#BBBBBB']

# colors = ['#228833', '#CCBB44', '#66CCEE', '#AA3377', '#BBBBBB']

data_names = [
    'gfp_adbr2',
    'sf_aicar',
    'sf_atp',
    'htr2a_5ht2a',
    'par1_throm',
    'mrg_3573',
    'neuro2a-sf_neuro2a-fbs',
    'pcdna_thap',
    # 'inoue_kreimer_2018',
    'gfp_adrb2-1_split',
    'gfp_adrb2-2_split',
    'gfp_adrb2-3_split',
    'gfp_adrb2-4_split',
    'gfp_adrb2-5_split',
    'sf_zns04_split',
    'sf_dfx_split',
    'sf_licl2_split',
    'sf_aicar_split',
    'sf_dex_split',
    'sf_cdcl2_split'
]


pretty_name_map = {
    'gfp_adbr2': 'GFP_ADRB2 (A[1uM], <)',
    'sf_aicar': 'SF_AICAR (*)',
    'sf_atp': 'SF_ATP',
    'htr2a_5ht2a': 'HTR2A_5HT2A',
    'par1_throm': 'PAR1_Throm',
    'mrg_3573': 'MRGPRX2 (R)_MRGPRX2 (R + A)',
    'neuro2a-sf_neuro2a-fbs': 'SF_FBS (Neuro2a cells)',
    'pcdna_thap': 'pcDNA_Thap',
    # 'inoue_kreimer_2018':,
    'gfp_adrb2-1_split': 'GFP_ADRB2 (A[10nM])',
    'gfp_adrb2-2_split': 'GFP_ADRB2 (A[1uM])',
    'gfp_adrb2-3_split': 'GFP_ADRB2 (R)',
    'gfp_adrb2-4_split': 'GFP_ADRB2 (R + A[10nM])',
    'gfp_adrb2-5_split': 'GFP_ADRB2 (R + A[1nM])',
    'sf_zns04_split': 'SF_ZnSO4',
    'sf_dfx_split': 'SF_DFX',
    'sf_licl2_split': 'SF_LiCl2',
    'sf_aicar_split': 'SF_AICAR',
    'sf_dex_split': 'SF_Dex',
    'sf_cdcl2_split': 'SF_CdCl2'
}

pretty_model_map = {
    'batch_dispersion_m50': 'keju',
    'no_motif_m50': 'no_motif',
    'batch_dispersion_m1': 'no_dispersion_grouping',
    'mpranalyze_unlabeled': 'MPRAnalyze (unlabeled)',
    'mpranalyze_labeled': 'MPRAnalyze',
    'mpranalyze': 'MPRAnalyze',
    'BCalm': 'BCalm',
    'BCalm_': 'BCalm'
}

promoter_order = ['minCMV', 'minProm', 'minTK']
promoter_colors = ['#CC6677', '#DDCC77', '#117733']
modality_colors = ['#004488', '#BB5566', '#DDAA33']