"""Compare inferential values against released tables. Standard library only.
Optional argument: extracted Overleaf directory. Export a metric ledger and report
all missing sequences. Do not automatically replace a manuscript value."""
from pathlib import Path
import csv,sys,json,math,re,hashlib
u=Path(__file__).resolve().parent
root=u.parent
paper=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else u/'paper'
if not (paper/'article.tex').is_file():paper=None
def get(k):
    q=root/k
    if not q.is_file() and k.startswith('analysis/'):q=root/'extension/ieee'/k
    return q
def rows(k):
    with get(k+'.csv').open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def js(k):return json.loads(get(k+'.json').read_bytes())
def first(k,**d):
    v=[r for r in rows(k) if all(r[a]==str(b) for a,b in d.items())]
    assert len(v)==1,(k,d)
    return v[0]
def textnums(s):
    s=s.replace('mm$^2$','mm')
    s=s.replace('--',' ').replace(r'\,','').replace('$','').replace('−','-').replace(r'95\%','').replace(r'.\linewidth','')
    s=re.sub(r'(?<=\d),(?=\d{3}\b)','',s)
    return re.findall(r'(?<![a-zA-Z])(?<![\d.])-?\d+(?:\.\d+)?',s)
res=[];mismatches=[];checked=set()
src={}
files=['article','results','discussion','table1','table2','risk','supplement','supplement-images','patch-rows']
files.extend(['checks','remark','pilot','figures/pilot-rows'])
if paper:
    for k in files:src[k]=[textnums(x) for x in (paper/(k+'.tex')).read_text('utf8').splitlines()]
def check(dest,key,source,values,n=3):
    a=[]
    for x,m in zip(values,[n]*len(values) if isinstance(n,int) else n):
        z=round(float(x),m);a.append(f'{z or 0:.{m}f}')
    checked.update(a)
    line='unattached'
    if paper:
        line=next((str(i+1) for i,l in enumerate(src[dest]) if any(l[j:j+len(a)]==a for j in range(len(l)))),None)
        if not line:mismatches.append((dest,key,a))
    res.append([dest,key,source,' '.join(a),line])
def add(dest,key,k,r,c='estimate lower upper',n=3):check(dest,key,k,[r[x] for x in c.split()],n)
R='results';S='supplement';I='supplement-images';T='table2'
def test():
    # Post hoc pathology checks, kept separate from the original inference families.
    base='pathology/results/';rob='pathology/robustness/results/'
    gr=base+'grade_changes'
    restrict=first(gr,sample='paired_in_S1',scheme='four_codes')
    add(R,'genomic S1 restriction',gr,restrict,'n gap lo hi',[0,3,3,3])
    for scheme in ['merge_01','merge_12','merge_23']:
        row=first(gr,sample='paired',scheme=scheme)
        add(S,'paired change '+scheme,gr,row,'change change_lo change_hi')
        if scheme=='merge_12':add(R,'paired recoding change',gr,row,'change change_lo change_hi')
    f=base+'selection'
    def sel(var,column='median'):
        return [float(first(f,variable=var,group=k)[column]) for k in ['included','remainder']]
    check(S,'age by grade availability',f,sel('age_at_initial_pathologic_diagnosis'),[0,1])
    check(S,'score by grade availability',f,sel('til_percentage'),2)
    C='checks'
    k=rob+'full_replay';a=js(k)
    assert a['counts_matching']==a['unet_matching']==a['accepted']==a['model_fields']==960
    assert all(a[v]==0 for v in ['invalid_centroids','absolute_count_change','absolute_pixel_change','absolute_type2_change','opaque_pixel_failures','mask_instances_without_info'])
    add(C,'raw scan replay',k,a,'model_slides model_fields',0)
    k=base+'selection_counts';n=js(k)
    check(S,'stage available by selection',k,[n['known_stage_graded'],n['known_stage_omitted']],0)
    check(C,'site counts outside pilot',k,[n['remainder']['n'],n['remainder']['sites']],0)
    check(C,'scan sizes MB',f,sel('file_MB'),0)
    check(C,'selected patch positivity',f,sel('tumour_positive_pct'),2)
    check(C,'published stromal densities',f,sel('sTIL'),0)
    check(C,'selection probabilities',f,[sel(z,'p_greater_with_half_ties')[0] for z in ['tumour_positive_pct','sTIL']])
    f=base+'source_exclusions';check(S,'exclusion counts',f,[sum(int(x['cases']) for x in rows(f))]+[x['cases'] for x in rows(f)[:3]],0)
    k=rob+'screen_totals';add(C,'accepted / no inflammatory / no nucleus',k,rows(k)[0],'fields zero_inflammatory_fields zero_nucleus_fields',0)
    k=rob+'slide_summaries'
    for code,dec in [('inflammatory_per_mm2',0),('unet_area_pct',2)]:
        add(C,'slide bootstrap '+code,k,first(k,metric=code),'boot_low boot_high',dec)
    k=rob+'split_halves'
    for row in rows(k)[:4]:
        if row['quantity']=='spearman_between_halves':add(C,'split halves '+row['metric'],k,row,'p50 p025 p975')
    add(C,'median absolute difference between halves',k,rows(k)[1],'p50',0)
    k=rob+'thresholds'
    add(C,'80% retention',k,rows(k)[2],'n_fields',0)
    add(C,'90% retention',k,rows(k)[4],'n_fields n_at_least_24',0)
    k=rob+'denominator';add(C,'denominator change',k,rows(k)[0],'original_median nominal_median',0)
    k=rob+'group_differences';a=rows(k)[0];add(C,'spacing medians',k,a,'median_up median_down',0);add(C,'spacing difference interval',k,a,'boot_low boot_high',0)
    k=base+'regions';a=[r for r in rows(k) if r['radius']=='6']
    def totals(*names):return [sum(int(r[name]) for r in a) for name in names]
    check(C,'source regions',k,[len(a)],0)
    check(C,'biopsy sampling frame',k,totals('cores','windows'),0)
    check(C,'types of matches',k,totals('inflammatory','tp','plasma','gran','connective'),0)
    check(C,'no match',k,totals('no_pair'),0)
    check(C,'cell reference counts',k,totals('lymph','immune'),0)
    check(R,'matches and predictions',k,totals('cores','tp','inflammatory'),0)
    check(R,'annotated lymphocytes',k,totals('lymph'),0)
    k=base+'cell_metrics'
    def val(metric,r=6):return float(first(k,metric=metric,radius=r)['estimate'])
    check('article','annotation correspondence',k,[100*val('lymph_precision'),100*val('lymph_recall')],1)
    check(R,'annotation recall',k,[100*val('lymph_recall')],1)
    check(C,'tolerance limits',k,[val('lymph_precision',r) for r in [4,8]])
    check(C,'model versus annotation area',k,[val('area_est_pct'),val('area_ref_pct')],2)
    for var,dec in [('bias_pp',2),('Dice',3)]:
        add(C,'area '+var,k,first(k,metric=var,radius=6),'estimate low high',dec)


    import statistics
    f='pilot20/results/slides'
    d=rows(f)
    def tot(col):return sum(float(name[col]) for name in d)
    assert len(d)==20 and tot('pass_technical')==20
    for j,r in enumerate(d,1):
        assert r['code']==f'S{j:02d}'
        add('figures/pilot-rows',r['code']+' map and field values',f,r,'til tumor tumour_positive_pct source_stromal_inflammatory_mm2 inflammatory nuclei field_inflammatory_mm2 unet_area_pct',[0,0,2,0,0,0,0,2])
        if paper:assert src['figures/pilot-rows'][j-1]==res[-1][3].split()
    check('article','pilot fields and slides',f,[tot('accepted'),len(d)],0)
    check(R,'slides passing pilot checks',f,[tot('pass_technical')],0)
    check(R,'sampled fields and nuclei',f,[tot('accepted'),tot('inflammatory'),tot('nuclei')],0)
    check('pilot','positions, accepted and per slide',f,[tot('examined'),tot('accepted'),int(d[0]['accepted'])],0)
    check('pilot','sampled area',f,[tot('accepted'),tot('area_mm2')],[0,3])
    check('pilot','upsampled images',f,[sum(r['hover_upsampled']=='True' for r in d)],0)
    assert all(int(z['accepted'])==48 for z in d)
    for k,places,dests in [('tumour_positive_pct',2,['pilot']),('source_stromal_inflammatory_mm2',0,['pilot']),('field_inflammatory_mm2',0,['pilot',R]),('unet_area_pct',2,[R])]:
        lo,m,hi=statistics.quantiles([float(r[k]) for r in d],n=4,method='inclusive')
        for dest in dests:check(dest,k+' median and IQR',f,[m,lo,hi],places)
    k='pilot20/results/overlap'
    z=rows(k)[0]
    assert int(z['n_primary'])==392 and int(z['n_technical'])==len(d)
    add('pilot','overlap with grade and field samples',k,z,'n_technical shared_primary_patients shared_field_slides n_field_pilot',0)
    for j,obj in enumerate(js('upgrade/results/pilot_example')):
        r=rows('pilot20/results/fields')[j]
        assert obj['field']==j+1==int(r['field']) and r['code']=='S01'
        assert len(obj['centroids'])==int(r['nuclei']) and sum(t for x,y,t in obj['centroids'])==int(r['inflammatory'])
        assert len(obj['positive_pixels'])==int(r['unet_positive_pixels'])
    k='paired/results/manual_summary';info=js(k)
    check('table1','N','upgrade/results/flow',[info['paired_n'],js('upgrade/results/flow')['core']],0)
    g=js('upgrade/results/flow')
    for j in ['age','score']:
        p=info['paired_'+('ai' if j=='score' else j)]
        q=g['core_'+j]
        check('table1',j+' median',k+' and upgrade/results/flow',[p['50%'],q[1]],[0,1] if j=='age' else 2)
        check('table1',j+' quartiles',k+' and upgrade/results/flow',[p['25%'],p['75%'],q[0],q[2]],0 if j=='age' else 2)
    a=info['paired_sex']['MALE'];b=g['core_sex']
    check('table1','men',k+' and upgrade/results/flow',[a,100*a/info['paired_n'],b,100*b/g['core']],[0,1,0,1])
    for name in ['core','extended']:
        check(I,'vital status '+name,'upgrade/results/flow',g[name+'_risk'],0)
        check(R,'deaths '+name,'upgrade/results/flow',[g[name],g[name+'_events']],0)
    for key in ['COAD','clinical','paired','AI']:check(R,key,'upgrade/results/flow',[g[key]],0)
    for r in rows('grading/results/counts')[:6]:
        check('article','Grasso '+r['group']+' '+r['source'],'grading/results/counts',[r['n']],0) if r['group']=='S12_grades' or r['source']=='all' else None
    for a,b in zip(['I','II','III','IV','Unknown'],js('upgrade/results/flow')['core_stage']+[0]):
        check('table1','stage '+a,k+' and upgrade/results/flow',[info['paired_stage'][a],b],0)
    for key,f in [('epithelial_given_stromal',T),('stromal_given_epithelial',T),('between_grades',R)]:
        add(f,key,k,info['partial_ranks'][key],'rho lo hi')
    for name in ['epithelial','stromal']:
        f='paired/results/manual_correlations';add(T,name,f,first(f,rule=name),'rho rho_lo rho_hi')
    for d in [R,'article']:add(d,'original paired contrast',k,info['stromal_minus_epithelial_rho'],'delta lo hi')
    f='extension/stats/original_contrasts'
    for d in [R,'article']:add(d,'historical grouping',f,rows(f)[1])
    f='analysis/paired_checks'
    for r in rows(f)[:6]:add(R if r['measure']=='tau_b_st_minus_ep' else T,r['measure'],f,r)
    f='analysis/ties';check(R,'tied pairs',f,[r['pct_tied'] for r in rows(f)[:2]],1)
    f='extension/slides/results/single_slide';add(R,'one slide',f,rows(f)[2])
    f='extension/stats/results/models';add(R,'polyserial',f,rows(f)[2])
    f='extension/stats/results/simulations';r=rows(f)[0]
    add(R,'null mean',f,r,'mean_gap')
    add(R,'directional tail',f,r,'directional_count replicates',0)
    add(S,'calibrated simulation',f,r,'latent_AI latent_E_S',5)
    add(S,'null distribution',f,r,'lo_gap hi_gap')
    check(R,'null tail percent',f,[float(r[k])*100 for k in ['directional_fraction','directional_mc_lo','directional_mc_hi']])
    f='upgrade/results/error_limits';add(R,'symmetric channel',f,rows(f)[2],'D_at_050 lo hi')
    check(S,'one-direction channels',f,[r['D_at_050'] for r in rows(f)[:2]])
    assert all(float(q['first_low_le_zero'])==.25 for q in rows(f)[:3])
    assert len(rows('upgrade/results/error_grid'))==1089
    f='replication/results/contrasts'
    check(R,'slide-matched contrasts',f,[first(f,**{'':v+'_difference'})['point'] for v in ('TIL_pct','regional','restricted','sTIL')])
    for d in ['article',R]:add(d,'stromal density',f,first(f,**{'':'sTIL_difference'}),'point lo hi')
    add(R,'within pipeline',f,first(f,**{'':'restricted_minus_regional_difference'}),'point lo hi')
    f='upgrade/results/alternate_gap'
    for r in rows(f):add(S,r['measure'],f,r,'D_alt estimate lo hi p holm equiv_p equiv_holm',[3]*4+[4]*4)
    f='upgrade/results/phenotypes'
    for r in rows(f)[::3]:add(S,r['phenotype'],f,r,'median q1 q3',2)
    for f in ['upgrade/results/phenotype_pairs','upgrade/results/tsr','upgrade/results/rna_gap']:
        for i,r in enumerate(rows(f)):
            if not r['p']:continue
            add(S,'row '+str(i+1),f,r,'estimate lo hi p holm',[4 if r.get('measure')=='change' else 3]*3+[4,4])
    f='upgrade/results/phenotype_grade_difference'
    row=rows(f)[0]
    add('discussion','grade probabilities',f,row,'stromal epithelial')
    for d in (R,S):add(d,'paired probability difference',f,row,'difference lower upper')
    add(S,'inflamed and excluded',f,row,'inflamed excluded',0)
    f='upgrade/results/msi_margins'
    m=rows(f)
    assert [x['group'] for x in m]==['MSI-H','MSS']
    check(S,'subgroup scores',f,[x[k] for x in m for k in ('median','q1','q3')],2)
    check('discussion','subgroup medians',f,[x['median'] for x in m],2)
    for g in ['stromal','epithelial']:
        check(S,g+' counts by MSI',f,[x[g+'_'+str(i)] for x in m for i in range(4)],0)
        for d in ([S,'discussion'] if g=='epithelial' else [S]):check(d,g+' ties by MSI',f,[x[g+'_ties_percent'] for x in m],1)
    f='upgrade/results/rna_gap'
    for d in ['article',R]:check(d,'largest adjusted RNA probability',f,[max(float(x['holm']) for x in rows(f))],4)
    f='upgrade/results/phenotype_pairs'
    add(R,'adjusted phenotype p',f,rows(f)[0],'holm')
    f0='upgrade/results/rna_gap';check(S,'transcript contrasts',f0,[x['D_gene'] for x in rows(f0)])
    f0='extension/rna/results/correlations'
    for gene in ('CD3E','CD8A'):add(R,gene,f0,first(f0,marker=gene,measure='Saltz',vial_rule='mean_vials'),'estimate')
    f0='upgrade/results/tsr';check(S,'area adjustment',f0,[r['estimate'] for r in rows(f0) if r['measure'] in ('unadjusted','adjusted')])
    for d in ['article',R]:add(d,'inflamed versus excluded',f,rows(f)[0],'estimate lo hi')
    f='paired/results/grade_counts'; counts=rows(f)
    check(R,'absent epithelial, of which mild stromal',f,[sum(int(counts[0][j]) for j in '0123'),counts[0]['1']],0)
    check(R,'merged middle stromal category',f,[sum(int(z[j]) for z in counts for j in '12')],0)
    f='upgrade/results/human_linkage'
    add(S,'phenotype linkage',f,first(f,source='Wu'),'available matched',0)
    add(S,'unmatched in either direction',f,first(f,source='Wu'),'source_only unmatched eligible',0)
    for nm in ['TSR22','TSR21']:add(S,nm,f,first(f,source=nm),'matched available',0)
    f='upgrade/results/tsr_overlap';add(S,'identical stroma values',f,rows(f)[0],'equal',0)
    f='upgrade/structure/results/factor_summary';check(S,'fold sizes',f,js(f)['fold_sizes'],0)
    f='upgrade/survival/results/refits';check(I,'valid paired refits',f,[rows(f)[j]['paired_valid'] for j in (0,2)],0)
    f='extension/vision/results/sample'; add(I,'pilot nuclei',f,rows(f)[0],'fields nuclei inflammatory',0)
    f='extension/clinical/pfi';add(I,'PFI sample',f,rows(f)[0],'n events',0)
    f='prognosis/results/flow';add(I,'colorectal survival counts',f,first(f,cohort='OS - Complete cases'),'COAD READ events',0)
    f='upgrade/structure/results/heterogeneity'; add(S,'site extremes',f,js(f),'smallest_site largest_site',0)
    f='upgrade/structure/results/sites';valid=int(first(f,site='DM')['valid'])
    check(S,'DM nonestimable and valid',f,[10000-valid,valid],0)
    f='extension/stats/results/simulations'; add(S,'null exceedances',f,rows(f)[0],'replicates directional_count absolute_count',0)
    f='upgrade/structure/results/negative_scenario';z=rows(f)[0]
    check(S,'MSI exclusions from contrast',f,[z['msi_high'],z['stable'],int(z['unknown'])+int(z['pole_only']),z['unknown'],z['pole_only']],0)
    f='upgrade/structure/results/common_scale'
    assert len(rows(f))==6 and all(int(x['valid'])==10000 and int(x['n'])==391 for x in rows(f))
    add(S,'latent Saltz gap',f,rows(f)[0],'gap gap_lower gap_upper')
    for x in rows(f):
        add(S,x['indicator']+' common scale',f,x,'gap ai_minus_gene lower upper r_stromal r_epithelial' if x['ai_minus_gene'] else 'gap r_stromal r_epithelial')
    f='upgrade/structure/results/negative_scenario'
    r=rows(f)[0]
    add(S,'remaining MSI groups',f,r,'unknown pole_only',0)
    add(S,'post hoc target and simulated mean',f,r,'target average_observed')
    add(S,'post hoc rejections',f,r,'rejected valid',0)
    check(S,'conditional sensitivity percent',f,[float(r[k])*100 for k in ('proportion','mc_low','mc_high')],2)
    f='upgrade/structure/results/factor_summary';r=js(f)
    assert r['valid_cv']==r['valid_resid']==10000
    for k in ['residual','difference']:add(R,k,f,r[k],'estimate low high')
    check(S,'conditional log scores',f,[r[k]['estimate'] for k in ('base','extended')])
    f='upgrade/structure/results/factor_fits';check(S,'RMS error',f,[r['rms_offdiag'] for r in rows(f)[:2]],4)
    f='upgrade/structure/results/interaction';r=js(f)
    check(R,'MSI interaction',f,[r[k] for k in ['estimate','low','high_limit','p_two_sided']])
    add(S,'interaction SE and statistic',f,r,'SE studentised',[4,3])
    add(S,'interaction p',f,r,'p_two_sided',4)
    f='extension/clinical/contrasts'
    for r in rows(f)[:2]:add(R,r['cohort'],f,r)
    for r in rows(f)[-2:]:add(I,r['measure'],f,r,n=2)
    check(I,'outside share',f,[first(f,measure=k,cohort='patient_mean_pct')['estimate'] for k in ('positive_outside','area_outside')],2)
    f='upgrade/structure/results/power'
    check(S,'test size',f,[float(rows(f)[0]['proportion'])*100],2)
    check(S,'power percent',f,[float(x['proportion'])*100 for x in rows(f)[1:]],2)
    f='upgrade/structure/results/heterogeneity';r=js(f)
    check(R,'mean and prediction limits',f,[r['estimate'],*list(r['HK'].values())[:4]])
    add(R,'omitted sites',f,r,'omitted_min omitted_max')
    add(S,'site SD',f,r,'tau')
    add(S,'modified HK',f,r['modified'],'lower upper')
    for file in ('patch_performance','external'):
        f='upgrade/imaging/results/'+file
        for q in rows(f):
            cols='precision precision_lo precision_hi recall recall_lo recall_hi'.split()
            check('patch-rows',q['model']+q.get('method',' Finland'),f,[float(q[j])*100 for j in cols],1)
            m=rows('upgrade/imaging/results/'+q['model']+'_'+q.get('method','Finland'))
            names=[r[''] for r in m];label='Stroma' if file=='external' else 'STR'
            n=sum(sum(int(r[t]) for t in names) for r in m)
            assert n==int(q.get('n',q.get('patches')))
            v=next(r for r in m if r['']==label)
            assert math.isclose(int(v[label])/sum(int(r[label]) for r in m),float(q['precision']))
            assert math.isclose(int(v[label])/sum(int(v[t]) for t in names),float(q['recall']))
            if file=='patch_performance':
                assert q['eligible']=='False'
                add('patch-rows',q['method']+' counts',f,q,'bg_correct muscle_to_stroma macro_F1',[0,0,3])
                check('patch-rows','stable '+q['model']+' '+q['method'],f,[100*float(q['unchanged'])],1)
            else:
                add('patch-rows',q['model']+' F1',f,q,'macro_F1')
                check(I,'external accuracy '+q['model'],f,[100*float(q['accuracy'])],1)
    f='extension/vision/results/alignment'
    check(I,'pilot score medians',f,[js(f)[v] for v in ('median_pilot_score','median_remaining_score')],2)
    f='extension/vision/results/field_contrasts'
    add(I,'inflammatory counts',f,first(f,analysis='all',variable='inflammatory'),'positive negative',2)
    for var,places in [('STR',1),('inflammatory',2)]:add(R,var,f,first(f,analysis='all',variable=var),'gap lo hi',places)
    f='replication/results/spatial'
    for q in rows(f):
        if q['measure']=='fraction_diff_pp':check(I,q['cut'],f,[-float(q['point']),q['cut'],-float(q['hi']),-float(q['lo']),q['n']],[2,0,2,2,0])
    f='upgrade/survival/results/coefficients'
    for c,term in [('colon','stromal_log_time'),('MSI','epithelial_log_time')]:
        add(R,c+' AI HR',f,first(f,cohort=c,AI_included=1,term='AI10'),'HR HR_lo HR_hi')
        add(R,c+' interaction',f,first(f,cohort=c,AI_included=1,term=term),'beta lo hi')
    f='survival_update/results/coefficients';add(R,'original PH',f,first(f,model='both',cohort='colon',form='constant',term='stromal'),'PH_rank_p',4)
    f='survival_update/results/rank_score';add(R,'earlier extended epithelial trend',f,first(f,model='both',cohort='MSI_stratified',form='split',term='epithelial'),'p')
    f='upgrade/survival/results/diagnostics'
    for c,t in [('colon','global_test'),('MSI','global_test'),('colon','stage_IV'),('colon','stage_block')]:
        add(R,c+' '+t,f,first(f,cohort=c,AI_included=1,form='continuous',term=t),'p')
    f='upgrade/survival/results/time_tests';add(R,'interaction tests',f,rows(f)[0],'p p_Holm',4)
    add(R,'interaction test',f,rows(f)[1],'p_Holm')
    f='upgrade/survival/results/split_sensitivity'
    for q in rows(f)[3:5]:add(I,q['stromal'],f,q,'HR lo hi')
    f='extension/clinical/pfi';add(I,'PFI',f,first(f,model='grades_and_AI',term='AI10'),'HR lower upper')
    add(I,'stromal PFI test',f,first(f,model='grades_and_AI',term='stromal_grade'),'PH_rank_p',4)
    f='prognosis/results/profiles';add(I,'colorectal median',f,first(f,cohort='OS'),'TIL_pct_50%',2)
    f='prognosis/results/cox';add(I,'broader series',f,first(f,endpoint='OS',model='Adjusted',term='til10'),'HR lower95 upper95')
    f='extension/clinical/crude'
    for q in rows(f):add('remark',q['term'],f,q,'HR lower upper')
    add('remark','crude trend',f,rows(f)[2],'PH_p',4)
    f='prediction/results/performance'
    for c in ['core','extended']:
        check('risk',c+' observed',f,[100*float(first(f,cohort=c,model='both',metric='observed')['value'])],2)
        for m in ['epithelial','both']:
            v=[float(first(f,cohort=c,model=m,metric=h)['value']) for h in ['predicted','AUC','Brier','slope']]
            check('risk',c+' '+m,f,[100*v[0],*v[1:]],[2,3,4,3])
        for h in ['AUC','Brier','slope']:
            r=first(f,cohort=c,model='both minus epithelial',metric=h)
            add(I,c+' '+h,f,r,'value lo hi',4 if h=='Brier' else 3)
            if h=='AUC':add(R,c+' '+h,f,r,'value lo hi')
    assert all(float(x['lo'])<=0<=float(x['hi']) for x in rows('prediction/results/decisions') if x['model']=='both minus epithelial')
    assert max(float(r['max_log_coef_error']) for r in rows('upgrade/survival/results/verification'))<1e-6
    for f in ['upgrade/ANALYSIS_PLAN.md','upgrade/ADDENDUM.md']:
        assert hashlib.sha256(get(f).read_bytes()).hexdigest()==js('upgrade/inputs')['sha256'][Path(f).name]
    if paper:
        with (u/'results/metric_ledger.csv').open('w',newline='',encoding='utf8') as fh:
            w=csv.writer(fh);w.writerow(['TeX','metric','source without extension','rounded values','line']);w.writerows(res)
        for k,ll in src.items():
            other=sorted({s for l in ll for s in l if '.' in s and s not in checked})
            if other:print('Other decimal tokens',k,', '.join(other))
        for x in mismatches:print('Mismatch',x)
        print(len(res),'metric groups,',sum(len(x[3].split()) for x in res),'entries,',len(mismatches),'mismatches')
        assert not mismatches
    else:
        stored=rows('upgrade/results/metric_ledger')
        assert [x[:4] for x in res]==[list(x.values())[:4] for x in stored]
        print('Stored metric ledger and numerical outputs agree. Supply the Overleaf folder for TeX comparison.')
    print('PASS. Selected numerical assertions and plan fingerprints verified.')
if __name__=='__main__':test()
