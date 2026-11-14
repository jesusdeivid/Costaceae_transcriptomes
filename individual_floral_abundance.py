#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Individual unigene TPM contributions, dominance, and confidence sensitivity.
Run in get_flower_candidate_genes. Requires matplotlib for figures; CSV/TSV uses stdlib.
"""
import argparse
import csv
import math
from pathlib import Path
from collections import defaultdict

SPECIES = ['congestiflorus','productus','pulverulentus','speciosus','strobilaceus','subsessilis']
SPECIES_LABEL = {'congestiflorus':'C. congestiflorus','productus':'C. juruanus',
 'pulverulentus':'C. pulverulentus','speciosus':'H. speciosa',
 'strobilaceus':'D. strobilaceus','subsessilis':'C. subsessilis'}
FAMILIES = ['AGAMOUS','AGL6','ARF','BB','CHS1','CUP','DFR','FLS','LNG1','PI','RAD','YABBY2']

def save_tsv(path, rows, columns):
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=columns,delimiter='\t',extrasaction='ignore')
        w.writeheader(); w.writerows(rows)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--base-dir',type=Path,default=Path('.'))
    ap.add_argument('--threshold',type=float,default=1.0,help='Exploratory TPM threshold (default: 1)')
    args=ap.parse_args()
    if args.threshold < 0: ap.error('--threshold must be nonnegative')
    base=args.base_dir.resolve()
    source=base/'07_salmon_integration'/'floral_salmon_candidates_all.tsv'
    out=base/'09_individual_abundance';out.mkdir(exist_ok=True,parents=True)
    with source.open(encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f,delimiter='\t')
        required={'species','family','protein_id','trinity_gene_id','final_confidence','TPM','NumReads','salmon_match'}
        if not required.issubset(set(reader.fieldnames or [])):
            raise ValueError('Missing columns: '+str(sorted(required-set(reader.fieldnames or []))))
        rows=list(reader)
    if not rows: raise ValueError('Input is empty')
    groups=defaultdict(list);seen=set()
    for r in rows:
        if r['final_confidence'] not in ('high_confidence','moderate_confidence'): continue
        if r['salmon_match']!='matched': raise ValueError('Unmatched candidate: '+r['protein_id'])
        k=(r['species'],r['trinity_gene_id'])
        if k in seen: raise ValueError('Repeated unigene: '+str(k))
        seen.add(k)
        if r['species'] not in SPECIES or r['family'] not in FAMILIES: raise ValueError('Unknown species/family '+str(k))
        for field in ('TPM','NumReads'):
            v=float(r[field]);
            if not math.isfinite(v) or v<0: raise ValueError('Invalid '+field+' for '+str(k))
        groups[(r['species'],r['family'])].append(dict(r))
    individual=[];summary=[]
    for species in SPECIES:
        for family in FAMILIES:
            g=sorted(groups[(species,family)],key=lambda r:(-float(r['TPM']),r['trinity_gene_id']))
            total=sum(float(r['TPM']) for r in g)
            high=sum(float(r['TPM']) for r in g if r['final_confidence']=='high_confidence')
            moderate=total-high
            max_tpm=float(g[0]['TPM']) if g else 0.0
            top_id=g[0]['trinity_gene_id'] if g else ''
            n_above=sum(float(r['TPM'])>=args.threshold for r in g)
            # HHI: 1/n if all equally abundant; 1 if one contributes all.
            hhi=sum((float(r['TPM'])/total)**2 for r in g) if total>0 else None
            summary.append({'species':species,'family':family,'n_unigenes':len(g),
              'n_high':sum(r['final_confidence']=='high_confidence' for r in g),
              'n_moderate':sum(r['final_confidence']=='moderate_confidence' for r in g),
              'n_TPM_ge_threshold':n_above,'sum_TPM':f'{total:.6f}',
              'sum_high_TPM':f'{high:.6f}','sum_moderate_TPM':f'{moderate:.6f}',
              'pct_moderate_TPM':f'{100*moderate/total:.3f}' if total>0 else '',
              'top_unigene':top_id,'top_TPM':f'{max_tpm:.6f}' if g else '',
              'top_pct_of_family':f'{100*max_tpm/total:.3f}' if total>0 else '',
              'HHI':f'{hhi:.6f}' if hhi is not None else ''})
            for rank,r in enumerate(g,1):
                v=float(r['TPM'])
                individual.append({'species':species,'family':family,
                    'trinity_gene_id':r['trinity_gene_id'],'protein_id':r['protein_id'],
                    'final_confidence':r['final_confidence'],'rank_within_family':rank,
                    'TPM':r['TPM'],'NumReads':r['NumReads'],
                    'family_sum_TPM':f'{total:.6f}',
                    'pct_of_family_TPM':f'{100*v/total:.3f}' if total>0 else '',
                    'TPM_ge_threshold':'yes' if v>=args.threshold else 'no'})
    icols=['species','family','trinity_gene_id','protein_id','final_confidence',
           'rank_within_family','TPM','NumReads','family_sum_TPM','pct_of_family_TPM','TPM_ge_threshold']
    scols=['species','family','n_unigenes','n_high','n_moderate','n_TPM_ge_threshold',
           'sum_TPM','sum_high_TPM','sum_moderate_TPM','pct_moderate_TPM',
           'top_unigene','top_TPM','top_pct_of_family','HHI']
    save_tsv(out/'individual_candidates_ranked.tsv',individual,icols)
    save_tsv(out/'family_species_dominance.tsv',summary,scols)
    top=sorted((r for r in summary if r['n_unigenes']),key=lambda r:-float(r['top_pct_of_family']))
    save_tsv(out/'family_species_ranked_by_dominance.tsv',top,scols)
    print('=== INDIVIDUAL FLORAL ABUNDANCE ===')
    print('Candidates:',len(individual),'High:',sum(r['final_confidence']=='high_confidence' for r in individual),
          'Moderate:',sum(r['final_confidence']=='moderate_confidence' for r in individual))
    print('Species-family combinations with candidates:',sum(r['n_unigenes']>0 for r in summary))
    print('Top contributors (only families with >=2 candidates):')
    for r in sorted((r for r in summary if r['n_unigenes']>=2),key=lambda x:-float(x['top_pct_of_family']))[:12]:
        print(f"  {r['species']:16} {r['family']:8} n={r['n_unigenes']:2} top={float(r['top_pct_of_family']):5.1f}% moderate={float(r['pct_moderate_TPM']):5.1f}%")
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        import numpy as np
        from matplotlib.colors import TwoSlopeNorm
        plt.rcParams['svg.fonttype']='none'
        plt.rcParams['pdf.fonttype']=42
        by_key={(r['species'],r['family']):r for r in summary}
        for metric,filename,title,cmap,vmin,vmax in [
            ('top_pct_of_family','heatmap_top_candidate_share','Dominant unigene contribution (%)','coolwarm',0,100),
            ('pct_moderate_TPM','heatmap_moderate_share','Moderate-confidence contribution (%)','coolwarm',0,100)]:
            values=np.array([[float(by_key[(sp,f)][metric]) if by_key[(sp,f)][metric]!='' else np.nan
                               for sp in SPECIES] for f in FAMILIES],dtype=float)
            fig,ax=plt.subplots(figsize=(11,7))
            cmapobj=plt.get_cmap(cmap).copy();cmapobj.set_bad('#e4e6e9')
            im=ax.imshow(np.ma.masked_invalid(values),vmin=vmin,vmax=vmax,cmap=cmapobj,aspect='auto')
            ax.set_xticks(range(len(SPECIES)),[SPECIES_LABEL[x] for x in SPECIES],rotation=35,ha='right')
            ax.set_yticks(range(len(FAMILIES)),FAMILIES)
            ax.set_title(title,pad=18)
            for i in range(len(FAMILIES)):
                for j in range(len(SPECIES)):
                    val=values[i,j]
                    ax.text(j,i,'—' if np.isnan(val) else f'{val:.0f}',ha='center',va='center',
                            fontsize=9,color='white' if not np.isnan(val) and (val>=75 or val<=25) else 'black')
            fig.colorbar(im,ax=ax,label='Percentage (%)',shrink=.85)
            fig.tight_layout()
            for ext in ('svg','pdf','png'):
                fig.savefig(out/f'{filename}.{ext}',dpi=300,bbox_inches='tight')
            plt.close(fig)
        # One page per species: each candidate is shown individually, grouped by family.
        for sp in SPECIES:
            rr=[r for r in individual if r['species']==sp]
            if not rr:continue
            rr.sort(key=lambda r:(FAMILIES.index(r['family']),r['rank_within_family']))
            labels=[r['family']+' | '+r['trinity_gene_id'].split('_TRINITY_')[-1] for r in rr]
            vals=[float(r['TPM']) for r in rr]
            colors=['#167c71' if r['final_confidence']=='high_confidence' else '#d99b3a' for r in rr]
            fig,ax=plt.subplots(figsize=(12,max(6,0.35*len(rr)+1.8)))
            y=np.arange(len(rr))
            ax.barh(y,vals,color=colors)
            ax.set_yticks(y,labels,fontsize=8)
            ax.invert_yaxis()
            ax.set_xlabel('Salmon TPM (unigene)')
            ax.set_title(SPECIES_LABEL[sp]+' — individual floral candidates')
            ax.grid(axis='x',alpha=.2);ax.set_axisbelow(True)
            from matplotlib.patches import Patch
            ax.legend(handles=[Patch(facecolor='#167c71',label='High confidence'),
                               Patch(facecolor='#d99b3a',label='Moderate confidence')],loc='lower right')
            fig.tight_layout()
            for ext in ('svg','pdf','png'):
                fig.savefig(out/f'individual_TPM_{sp}.{ext}',dpi=300,bbox_inches='tight')
            plt.close(fig)
        print('Figures: 2 heatmaps + 6 species-level individual TPM barplots (SVG/PDF/PNG)')
    except ImportError:
        print('matplotlib/numpy unavailable: TSV tables generated, plots skipped. Install: pip install matplotlib numpy')
    print('Output:',out)

if __name__=='__main__':main()
