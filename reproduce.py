"""Publication-specific reproduction from verified processed records.
Derived from the final original Python source; excludes private source-document audits.
Use a fresh output directory. Python stage can run without R.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import csv, math, shutil, subprocess, os, json
import numpy as np
import numeric_helpers as replay
ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / 'Results'
ROADS = ('MMW', 'KTR', 'MDR')
SEED = 20261208
NAMESPACE = 706
BOOT_N = 10000
INDEX_NAMES = ('p95', 'bti', 'cv', 'tti', 'pti')
NOMINAL = {'Morning': ('07:00', '10:00'), 'Midday': ('10:00', '15:00'), 'Evening': ('16:00', '19:00')}

def csv_read(path):
    with path.open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))

def field_summary(runs, output):
    old = {row['session']: row for row in csv_read(RESULTS / 'data/sessions_reconciled.csv')}
    sessions = []
    for sid in SESSION_IDS:
        group = [r for r in runs if r['session'] == sid]
        first = group[0]
        q = [r['queue_trip'] for r in group]
        d = [r['intersection_trip'] for r in group]
        labels = Counter(r['cause'] for r in group)
        mean = float(np.mean(replay.ts(group)))
        session = dict(session=sid, label=first['label'], corridor=first['corridor'], date=first['date'],
            corridor_date=first['corridor'] + '_' + first['date'], band=first['period'], later=first['later'],
            nominal_start=NOMINAL[first['period']][0], nominal_end=NOMINAL[first['period']][1],
            actual_departure=min(r['departure'] for r in group), actual_arrival=max(r['arrival'] for r in group),
            n=len(group), mean_time=mean, mean_log=float(np.log(replay.ts(group)).mean()),
            t_free=float(output[first['corridor']]), ratio=mean / output[first['corridor']],
            queue_mean=float(np.mean(q)), queue_first=q[0], queue_published=float(old[sid]['queue_published']),
            queue_min=min(q), queue_max=max(q), queue_recorded=len(q), queue_positive=sum(x > 0 for x in q),
            queue_trip_values=' / '.join(f'{x:g}' for x in q), queue_all_entries_identical=int(len(set(q)) == 1),
            delay_mean=float(np.mean(d)), delay_min=min(d), delay_max=max(d), delay_recorded=len(d),
            delay_positive=sum(x > 0 for x in d), delay_trip_values=' / '.join(f'{x:g}' for x in d),
            delay_all_entries_identical=int(len(set(d)) == 1),
            cause_summary=' / '.join(f'{label} ({count})' for label, count in sorted(labels.items())),
            cause_published=old[sid]['cause_published'], roadwork_primary_n=sum(r['roadwork_cause'] for r in group),
            roadwork_primary_any=int(any(r['roadwork_cause'] for r in group)),
            roadwork_incident_n=sum(r['roadwork_incident'] for r in group),
            roadwork_incident_any=int(any(r['roadwork_incident'] for r in group)),
            roadwork_published=int(old[sid]['roadwork_published']))
        assert session['queue_first'] == session['queue_published']
        sessions.append(session)
        for r in group:
            r['corridor_date'] = session['corridor_date']
            r['roadwork_published'] = session['roadwork_published']
            r['roadwork_primary_any'] = session['roadwork_primary_any']
            r['roadwork_incident_any'] = session['roadwork_incident_any']
    return sessions

def group(rows, key):
    result = defaultdict(list)
    for row in rows:
        result[row[key]].append(row)
    return result

def summaries(rows, reference):
    count = len(rows)
    if not count:
        return dict(n=0, n_sessions=0, n_dates=0)
    t = replay.ts(rows)
    pct = np.quantile(t, [.50, .80, .85, .90], method='linear')
    if count == 1:
        # The all-flagged scenario leaves one KTR evening run.
        value = t[0]
        base = dict(mean=value, sd=None, p95=value, cv=None, tti=value / reference,
                    pti=value / reference, bti=0.0)
    else:
        base = replay.metrics(t, reference)
    return dict(n=count, n_sessions=len(group(rows, 'session')), n_dates=len(group(rows, 'date')),
                free_reference=reference, total=sum(r['seconds'] for r in rows) / 60, **base,
                median=pct[0], min=t.min(), max=t.max(), range=t.max() - t.min(), p80=pct[1], p85=pct[2],
                p90=pct[3], p80_p50=pct[1] / pct[0])

def partitions(rows):
    results = []
    for scale, transform in (('minutes', np.asarray), ('log_minutes', np.log)):
        all_times = transform(replay.ts(rows))
        total = float(np.sum((all_times - all_times.mean()) ** 2))
        for hierarchy in ('broad', 'three_band'):
            bands = group(rows, 'broad' if hierarchy == 'broad' else 'period')
            band_values = [transform(replay.ts(d)) for d in bands.values()]
            ss_b = replay.between_ss(band_values, all_times.mean())
            ss_s = 0.0
            ss_w = 0.0
            for band, vals in zip(bands.values(), band_values):
                parts = [transform(replay.ts(s)) for s in group(band, 'session').values()]
                ss_s += replay.between_ss(parts, vals.mean())
                ss_w += sum(np.sum((sub - sub.mean()) ** 2) for sub in parts)
            np.testing.assert_allclose(total, ss_b + ss_s + ss_w, atol=1e-10, rtol=1e-10)
            assert min(ss_b, ss_s, ss_w) >= 0
            results.append(dict(scale=scale, hierarchy=hierarchy, groups=' / '.join(f'{k}: {len(v)}' for k, v in bands.items()),
                n=len(rows), sessions=len(group(rows, 'session')), dates=len(group(rows, 'date')),
                n_bands=len(bands), total_ss=total, between_band_ss=ss_b, between_session_within_band_ss=ss_s,
                within_session_ss=ss_w, between_band_percent=ss_b / total * 100 if total else None,
                between_session_within_band_percent=ss_s / total * 100 if total else None,
                within_session_percent=ss_w / total * 100 if total else None))
    return results

def cells(rows):
    return {'Pooled': rows, 'Morning': [r for r in rows if not r['later']],
            'Mixed later': [r for r in rows if r['later']],
            **{band: [r for r in rows if r['period'] == band] for band in ('Midday', 'Evening')}}

def scenarios(runs):
    yield 'all_48', [], runs
    for field, label in (('session', 'omit_session'), ('corridor_date', 'omit_day')):
        for value, subset in group(runs, field).items():
            yield f'{label}:{value}', subset, [r for r in runs if r[field] != value]
    ktr6 = lambda r: r['session'] == 'KTR.29.Evening' and r['trip'] == 6
    mmw1 = lambda r: r['session'] == 'MMW.24.Morning' and r['trip'] == 1
    for name, omit in (
        ('omit_KTR_29_trips_7_8', lambda r: bool(r['corrected_run_sensitivity'])),
        ('omit_MMW_24_trip_1', mmw1),
        ('omit_both_flag_sets', lambda r: bool(r['corrected_run_sensitivity']) or mmw1(r)),
        ('omit_KTR_29_trip_6', ktr6),
        ('omit_KTR_29_trip_6_and_MMW_24_trip_1', lambda r: ktr6(r) or mmw1(r)),
        ('omit_all_four_flagged', lambda r: ktr6(r) or mmw1(r) or bool(r['corrected_run_sensitivity'])),
    ):
        yield name, [r for r in runs if omit(r)], [r for r in runs if not omit(r)]

def sensitivity(runs, references):
    result, variance, deletions, contrasts = [], [], [], []
    for scenario, removed, rows in scenarios(runs):
        deletions.append(dict(scenario=scenario, omitted=len(removed), retained=len(rows),
            omitted_ids=' / '.join(f'{r["corridor_date"]}.{r["trip"]}' for r in removed)))
        for road, sub in group(rows, 'corridor').items():
            grouped = cells(sub)
            free_n = sum(r['condition'] == 'Free' for r in sub)
            by_period = {band: summaries(cell, references[road]) for band, cell in grouped.items()}
            for band, all_metrics in by_period.items():
                result.append(dict(scenario=scenario, corridor=road, band=band, **all_metrics,
                                   free_runs_remaining=free_n, rebuilt_free_undefined=free_n == 0))
            variance.extend(dict(scenario=scenario, corridor=road, **p) for p in partitions(sub))
            m, late = by_period['Morning'], by_period['Mixed later']
            contrasts.append(dict(scenario=scenario, corridor=road, morning_n=m['n'], later_n=late['n'],
                later_to_morning_mean=late['mean'] / m['mean'] if m['n'] and late['n'] else None,
                pooled_minus_morning_bti=by_period['Pooled']['bti'] - m['bti'] if m['n'] else None,
                pooled_minus_mixed_later_bti=by_period['Pooled']['bti'] - late['bti'] if late['n'] else None))
    assert len(deletions) == 25
    return result, variance, deletions, contrasts

def check_flagged_independently(runs, metrics):
    from fractions import Fraction

    masks = {
        'omit_KTR_29_trip_6': {('KTR', '2026-09-29', 6)},
        'omit_KTR_29_trip_6_and_MMW_24_trip_1': {('KTR', '2026-09-29', 6), ('MMW', '2026-09-24', 1)},
        'omit_all_four_flagged': {('KTR', '2026-09-29', i) for i in (6, 7, 8)} | {('MMW', '2026-09-24', 1)},
    }
    checker = []
    for name, excluded in masks.items():
        for road in ROADS:
            t = sorted(r['seconds'] for r in runs if r['corridor'] == road and
                       (r['corridor'], r['date'], r['trip']) not in excluded)
            n = len(t)
            mean = Fraction(sum(t), n)
            j, remainder = divmod(19 * (n - 1), 20)
            q = Fraction((20 - remainder) * t[j] + remainder * t[j + 1], 20)
            bti = float(100 * (q - mean) / mean)
            pipeline = next(r for r in metrics if (r['scenario'], r['corridor'], r['band']) == (name, road, 'Pooled'))
            assert n == pipeline['n'] and math.isclose(bti, pipeline['bti'], abs_tol=1e-10)
            checker.append(dict(scenario=name, corridor=road, n=n, mean_seconds=str(mean), p95_seconds=str(q),
                                pooled_bti_exact_fraction=float(bti), pooled_bti_pipeline=float(pipeline['bti'])))
    return checker

def baseline_checks(groups, references):
    baselines, influence, ranks = [], [], []
    for road, rows in groups.items():
        free_rows = [r for r in rows if r['condition'] == 'Free']
        t, ref = replay.ts(rows), replay.ts(free_rows)
        order = sorted(t)
        x = (len(t) - 1) * .15
        baselines.append(dict(corridor=road, n_free=len(ref), n_sessions=len(group(free_rows, 'session')),
            sessions=' / '.join(group(free_rows, 'session')), free_min=ref.min(), free_max=ref.max(),
            free_mean=ref.mean(), free_sd=np.std(ref, ddof=1), minimum=t.min(),
            p15=np.quantile(t, .15), p15_lower_rank=math.floor(x)+1, p15_upper_rank=math.ceil(x)+1,
            p15_lower_order_min=order[math.floor(x)], p15_upper_order_min=order[math.ceil(x)],
            free_trip_ids=' / '.join(f'{r["date"]}.{r["trip"]}' for r in free_rows)))
        variants = [('observed_free_mean', references[road]), ('minimum', t.min()), ('p15', np.quantile(t, .15))]
        variants += [(f'omit_free_{r["date"]}.{r["trip"]}', np.delete(ref, j).mean()) for j, r in enumerate(free_rows)]
        for band, sub in cells(rows).items():
            for name, ff in variants:
                stats = summaries(sub, ff)
                influence.append(dict(corridor=road, band=band, definition=name, denominator=ff,
                                      pti=stats['pti'], tti=stats['tti'], bti=stats['bti']))
    for band in ('Pooled', 'Morning', 'Mixed later', 'Midday', 'Evening'):
        for variant in ('observed_free_mean', 'minimum', 'p15'):
            eligible = [r for r in influence if r['band'] == band and r['definition'] == variant]
            for field in (('pti', 'tti', 'bti', 'cv', 'p80_p50') if variant == 'observed_free_mean' else ('pti', 'tti')):
                values = {r['corridor']: (r[field] if field in r else
                          summaries(cells(groups[r['corridor']])[band], r['denominator'])[field]) for r in eligible}
                for road, value in values.items():
                    ranks.append(dict(band=band, reference=variant, metric=field, corridor=road, value=value,
                                      rank_largest_first=1 + sum(x > value for x in values.values())))
    for road in ROADS:
        for band in ('Pooled', 'Morning', 'Mixed later', 'Midday', 'Evening'):
            selected = [r['bti'] for r in influence if r['corridor'] == road and r['band'] == band]
            assert all(value == selected[0] for value in selected)
    return baselines, influence, ranks

def uncertainty(groups, references):
    intervals, draws, support = [], [], []
    for j, (road, rows) in enumerate(groups.items()):
        grouped = cells(rows)
        ref = references[road]
        for k, band in enumerate(('Pooled', 'Morning', 'Mixed later')):
            sub = grouped[band]
            seq = np.random.SeedSequence([SEED, NAMESPACE, j, k])
            rng = np.random.Generator(np.random.PCG64(seq))
            x = replay.ts(sub)
            sampled = x[rng.integers(0, len(x), size=(BOOT_N, len(x)))]
            for metric, estimates in replay.metrics(sampled, ref).items():
                if metric not in INDEX_NAMES:
                    continue
                lo, hi = np.quantile(estimates, [.025, .975], method='linear')
                intervals.append(dict(corridor=road, band=band, metric=metric,
                    estimate=summaries(sub, ref)[metric], lower=lo, upper=hi, n=len(sub),
                    n_sessions=len(group(sub, 'session')), n_days=len(group(sub, 'date')), replicates=BOOT_N,
                    conditional_on_free_reference=metric in ('tti', 'pti'), seed_entropy='/'.join(map(str, seq.entropy))))
        pair_m = list(product(group(grouped['Morning'], 'session'), repeat=2))
        pair_l = list(product(group(grouped['Mixed later'], 'session'), repeat=2))
        keyed = group(rows, 'session')
        days = group(rows, 'date')
        options = [
            ('paired_days', 'Pooled', list(product(days, repeat=2)), days, 16),
            ('broad_band_blocks', 'Morning', pair_m, keyed, 8),
            ('broad_band_blocks', 'Mixed later', pair_l, keyed, 8),
            ('independent_broad_band_blocks', 'Pooled', [a + b for a, b in product(pair_m, pair_l)], keyed, 16),
        ]
        for scheme, band, possibilities, lookup, target in options:
            for version in ('fixed_reference', 'joint_free_label_reference'):
                variants = []
                for k, selection in enumerate(possibilities, 1):
                    chosen = [row for key in selection for row in lookup[key]]
                    assert len(chosen) == target
                    if scheme == 'paired_days':
                        assert Counter(r['broad'] for r in chosen) == {'Morning': 8, 'Mixed later': 8}
                    ff = replay.ts([r for r in chosen if r['condition'] == 'Free'])
                    valid = version == 'fixed_reference' or bool(len(ff))
                    stats = replay.metrics(replay.ts(chosen), ref if version == 'fixed_reference' or not valid else ff.mean())
                    d = dict(corridor=road, scheme=scheme, band=band, reference_variant=version, draw=k,
                        n=len(chosen), weight=1/len(possibilities), selected=' / '.join(selection),
                        n_free=len(ff), ratio_defined=valid, observed_midday=sum(r['period'] == 'Midday' for r in chosen),
                        observed_evening=sum(r['period'] == 'Evening' for r in chosen))
                    for metric in INDEX_NAMES:
                        d[metric] = float(stats[metric]) if valid or metric not in ('tti', 'pti') else None
                    variants.append(d)
                assert math.isclose(sum(d['weight'] for d in variants), 1)
                draws.extend(variants)
                for metric in INDEX_NAMES:
                    values = [d[metric] for d in variants if d[metric] is not None]
                    support.append(dict(corridor=road, scheme=scheme, band=band, reference_variant=version,
                        metric=metric, ordered_draws=len(variants), defined_draws=len(values),
                        undefined_weight=1-len(values)/len(variants), distinct_estimates=len({round(v, 12) for v in values}),
                        min_observed_support=min(values) if values else None, max_observed_support=max(values) if values else None))
                if version == 'fixed_reference':
                    fixed = variants
                else:
                    for a, b in zip(fixed, variants):
                        assert all(a[m] == b[m] for m in ('p95', 'bti', 'cv'))
    return intervals, draws, support

def order_bounds():
    output, miss = [], []
    for p in (.95, .80):
        for label, alpha in (('one_sided', .05), ('equal_tailed', .025)):
            n = next(j for j in range(1, 500) if p ** j <= alpha)
            lower_rank = None
            lower_tail = 0
            if label == 'equal_tailed':
                eligible = [(k, sum(math.comb(n, j)*p**j*(1-p)**(n-j) for j in range(k))) for k in range(1, n+1)]
                lower_rank, lower_tail = max((k, prob) for k, prob in eligible if prob <= alpha)
            output.append(dict(percentile=p, tail=label, allowable_tail=alpha, n=n, lower_rank=lower_rank,
                upper_rank=n, lower_tail=lower_tail, miss_probability=p ** n,
                previous_miss_probability=p ** (n - 1), achieved_coverage=1 - p ** n - lower_tail))
        for n in (8, 16):
            miss.append(dict(percentile=p, n=n, probability_all_runs_below_quantile=p**n))
    return output, miss


def load_runs():
    rows = csv_read(RESULTS / 'data/runs_validated.csv')
    ints = ('day','trip','later','seconds','delayed','parking','roadwork_incident','roadwork_cause','market','corrected_run_sensitivity','roadwork_published','roadwork_primary_any','roadwork_incident_any')
    floats = ('minutes','distance_km','rate','speed','queue_trip','intersection_trip')
    for row in rows:
        for key in ints: row[key] = int(row[key])
        for key in floats: row[key] = float(row[key])
        assert math.isclose(row['minutes'],row['seconds']/60,abs_tol=1e-12)
    assert len(rows)==48 and len({(r['corridor'],r['date'],r['trip']) for r in rows})==48
    return rows

def empirical_curves(grouped):
    sizes = (16,32,64,128)
    jobs = np.random.SeedSequence(SEED).spawn(len(ROADS)*(1+len(sizes)))
    curves=[]
    for k, road in enumerate(ROADS):
        x=replay.ts(grouped[road])
        for j,n in enumerate(sizes,1):
            rng=np.random.Generator(np.random.PCG64(jobs[k*5+j].spawn(1)[0]))
            draws=x[rng.integers(len(x),size=(5000,n))]
            lo,hi=np.quantile(np.quantile(draws,.95,axis=1,method='linear'),[.025,.975],method='linear')
            curves.append(dict(corridor=road,n=n,lo=lo,hi=hi,width=hi-lo,resamples=5000))
    return curves

def compare_csv(a,b):
    x,y=csv_read(a),csv_read(b)
    assert len(x)==len(y) and list(x[0])==list(y[0]), (a,'shape or columns')
    maxdiff=0.0
    for i,(r,s) in enumerate(zip(x,y)):
        for k,v in r.items():
            w=s[k]
            if v==w: continue
            try: delta=abs(float(v)-float(w)); assert math.isclose(float(v),float(w),rel_tol=1e-11,abs_tol=1e-11)
            except (ValueError,AssertionError): raise AssertionError((str(a),i,k,v,w))
            maxdiff=max(maxdiff,delta)
    return {'file': str(a.relative_to(a.parents[1])), 'rows': len(x), 'max_absolute_difference':maxdiff, 'byte_identical':a.read_bytes()==b.read_bytes()}

def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--rscript',help='Optional path to Rscript; runs original R model stage')
    args=parser.parse_args(); out=args.out.resolve()
    if out.exists(): parser.error('Choose a fresh output directory')
    for sub in ('data','tables','models','figures','logs'): (out/sub).mkdir(parents=True)
    runs=load_runs(); grouped=group(runs,'corridor')
    refs={road:replay.ts([r for r in rows if r['condition']=='Free']).mean() for road,rows in grouped.items()}
    global SESSION_IDS
    SESSION_IDS=[r['session'] for r in csv_read(RESULTS/'data/sessions_reconciled.csv')]
    sessions=field_summary(runs,refs)
    metrics,variance,deletion,contrasts=sensitivity(runs,refs)
    flagged=[r for r in metrics if r['band']=='Pooled' and not r['scenario'].startswith(('omit_session:','omit_day:'))]
    baseline,influence,ranks=baseline_checks(grouped,refs)
    intervals,draws,support=uncertainty(grouped,refs)
    bounds,miss=order_bounds()
    saved={
      'data/runs_validated.csv':runs,'data/sessions_reconciled.csv':sessions,
      'tables/period_descriptive.csv':[r for r in metrics if r['scenario']=='all_48'],
      'tables/free_baselines.csv':baseline,'tables/variance_sensitivity.csv':variance,'tables/deletion_audit.csv':deletion,
      'tables/metric_sensitivity.csv':metrics,'tables/deletion_contrasts.csv':contrasts,'tables/flagged_sensitivity.csv':flagged,
      'tables/independent_flagged_checks.csv':check_flagged_independently(runs,metrics),
      'tables/baseline_sensitivity.csv':influence,'tables/metric_rankings.csv':ranks,
      'tables/trip_bootstrap.csv':intervals,'tables/block_draws.csv':draws,'tables/block_support.csv':support,
      'tables/order_statistic_bounds.csv':bounds,'tables/p95_miss_probability.csv':miss,'figures/figure_4_data.csv':empirical_curves(grouped)}
    checks=[]
    for path,rows in saved.items():
        replay.write_csv(out/path,rows)
        checks.append(compare_csv(out/path,RESULTS/path))
    assert len(contrasts)==75 and all(r['pooled_minus_morning_bti']>0 and r['pooled_minus_mixed_later_bti']>0 for r in contrasts)
    if args.rscript:
        subprocess.run([args.rscript,'--vanilla',str(ROOT/'Analysis/models_and_figures.R'),str(out),str(ROOT/'Analysis/reference')],check=True,env={**os.environ,'LC_ALL':'C'})
        for p in sorted((out/'models').glob('*.csv')):
            checks.append(compare_csv(p,RESULTS/'models'/p.name))
    report={'python_files_compared':len(saved),'r_requested':bool(args.rscript),'comparisons':checks}
    (out/'logs/comparison.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__': main()
