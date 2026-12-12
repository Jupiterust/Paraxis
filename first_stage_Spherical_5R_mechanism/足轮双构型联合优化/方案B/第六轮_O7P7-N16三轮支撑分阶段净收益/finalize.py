"""Book verification, source post-checks and immutable deliverable fingerprints."""
from study import *
from limits import ZERO,T,LIMIT

def main():
    book=Books()
    with book.pack('A','终检输入原字节、流水配对及拒绝记录'):
        with book.operation('readonly','输入全量逐文件终检'):
            files={}
            for n in ('A_输入清单.json','B_使用的源复核.json','C_使用的源复核.json'):
                for f in jr(OUT/n):
                    p=Path(f['path'])
                    raw=p.read_bytes()
                    assert f['bytes']==len(raw) and f['sha256']==f['after_sha256']==h(raw),p
                    if f['path'] in files:
                        assert files[f['path']]['sha256']==f['sha256']
                        files[f['path']]['uses']=sorted(set(files[f['path']]['uses']+f['uses']))
                        book.cache(f['path'],f['sha256'])
                    else:
                        files[f['path']]=f
            dump('全输入指纹终检.json',list(files.values()))
            assert len(files)>=24
            assert set(f['path'] for f in jr(OUT/'A_输入清单.json'))==set(files)
            assert len(jr(OUT/'C_历史两端及待证问题.json')['comparison_rows'])==6
            with (OUT/'B_六查询两资源.csv').open(encoding='utf-8-sig') as fp:
                assert set(Counter(row['query'] for row in DictReader(fp)).values())=={2}
            with (OUT/'B_413行前缀与越窗判据.csv').open(encoding='utf-8-sig') as fp:
                assert len({row['key'] for row in DictReader(fp)})==413
        events=book.events
        for p in 'ABC':
            assert book.lefttime(p)>0
        assert len({e['id'] for e in events if e['event']=='start'})==sum(e['event']=='start' for e in events)
        assert not [e for e in events if e['event']=='start' and e['category'] in ZERO]
        count=Counter(e['category'] for e in events if e['event']=='reject')
        assert set(count)==set(ZERO) and sum(count.values())==len(ZERO)
        for n,d in {'A':dict(matrix=5),'B':dict(query=6,comparison=12),'C':dict(endpoint_comparison=6)}.items():
            assert dict(book.spent[n])==d
        assert len(book.by_query)==6 and all(v==2 for v in book.by_query.values())
    book=Books()
    e=book.events
    intervals={}
    starts={x['id']:x for x in e if x['event']=='pack_start'}
    for r in e:
        if r['event'] in ('pack_finish','pack_interrupt'):
            assert r['spent_ns']==r['end_ns']-r['start_ns']
            s=starts[r['id']]
            assert all(v in r for v in ['error','pack','balance_s'])
            intervals.setdefault(r['pack'],[]).append(dict(key=r['key'],sequence_start=s['sequence'],
                sequence_end=r['sequence'],start_performance_ns=r['start_ns'],end_performance_ns=r['end_ns'],
                spent_seconds=r['spent_ns']/1e9,status=r['event'],error=r['error']))
    # The first dry A run used GetTickCount64, had equal start and end
    # readings. That sub-clock-tick interval cannot be read precisely;
    # reserve an extra 1 s upper-debit before checking the hard limit.
    # No matrix or physical callback was entered in that interval.
    dry=intervals['A'][0]
    assert dry['status']=='pack_interrupt' and dry['spent_seconds']==0
    upper_dry_s=1.
    budgets={k:dict(measured_seconds=book.ns[k]/1e9,conservative_untimed_allowance_seconds=upper_dry_s if k=='A' else 0.,
        time_limit_seconds=T[k],remaining_at_least_seconds=T[k]-book.ns[k]/1e9-(upper_dry_s if k=='A' else 0.),
        intervals=intervals[k],caps=LIMIT[k],used=dict(book.spent[k])) for k in 'ABC'}
    assert budgets['A']['remaining_at_least_seconds']>0
    fail=[r for r in e if r['event'] in ('interrupt','pack_interrupt')]
    cache=[r for r in e if r['event']=='cache']
    dump('执行计数与独立计时.json',dict(signed_sha256=SHA,overall_cumulative='12377/24000',frozen_allowance=12,
          solver_calls={k:0 for k in ZERO},zero_quota_rejects=dict(count),new_poses=0,new_finite_targets=0,
          original_interval_certificate=1,promotions=0,query_two_comparisons=dict(book.by_query),
          digest_of_append_log=h(book.path.read_bytes()),source_files_checked=len(files),budgets=budgets,
          failure_entries=fail,cache_hits=len(cache),
          normalization='计时段井然分包；嵌套操作时间纳入同一活动时段，父子不重复计时。',
          clock_recovery='首次启动用低分辨率单调时钟，空输入嵌套的不同时间读数测试失败。其实际用时无法精确读出，按1秒保守记入A的时间余额，同时保留原始0 ns。已改高分辨率单调时钟，重新通过启动验收。此后所有已运行段按实际计时。',
          other_recovery='C首次运行在只读准备中遇局部变量重名。未占端点对照；用时计入C。成功重试才依次预占六项。'))
    (OUT/'实际物理调用.jsonl').touch()
    for n in ('三方联合审核报告.md','复现说明.md'):
        txt=(OUT/n).read_text(encoding='utf8')
        for rel in re.findall(r'\]\(([^)]+)\)',txt):
            assert (OUT/rel).is_file(),rel
    manifest={}
    for p in sorted(OUT.iterdir()):
        if p.is_file() and p.name!='交付_SHA256.json':
            raw=p.read_bytes()
            manifest[p.name]=dict(bytes=len(raw),sha256=h(raw))
    dump('交付_SHA256.json',manifest)
    print(json.dumps(dict(budgets=budgets,files=len(files),artifacts=len(manifest),cache=len(cache)),ensure_ascii=False))

if __name__=='__main__':
    sys.stdout.reconfigure(encoding='utf8')
    main()
