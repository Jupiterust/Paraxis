"""Fresh-directory replay of the delivered A/B/C call definitions."""
from pathlib import Path
import run
import verify_supplement

directory=Path(__file__).resolve().parent
if any((directory/name).exists() for name in run.FN.values()):
    raise SystemExit("请在项目下同级的空研究目录复现，保留目前三账。")
arch=run.archive_inputs()
F,alt,lift,wheel,geometry,domain,mass,pins=arch
A=run.a_package(F,geometry,mass)
if A is None:
    run.finalize(A,[],None,pins)
    raise SystemExit("A 未通过，停点")
chosen,seeds,endpoint=run.choose_priority(F,alt,lift,wheel,geometry,domain,mass)
# The executed study resumed B with the source endpoint rows on disk.
# A fresh replay evaluates each complete 260-row batch in the same order.
run.CACHE.clear()
run.REUSED.clear()
decision=run.finish_candidates(chosen,endpoint,F,alt,lift,wheel,geometry,domain,mass) if chosen else None
run.finalize(A,chosen,decision,pins)
if chosen:
    run.save("BC_完整回放执行指纹.json",run.j(directory/"执行冻结与指纹.json"))
    verify_supplement.archive_inputs=lambda *args: arch
    run.COUNT.clear()
    verify_supplement.main()

