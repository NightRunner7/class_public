"""Write profile/<param>.txt and the plots from a PROSPECT profile folder.

Replaces `prospect-analyse`, which raises KeyError for profile runs in
prospect-public 24.0.2 (run.analyse: "if ... global_optimisation" should be "elif").
Usage: python analyse_profile.py output/m15
"""
import sys
from prospect.run import load
from prospect.tasks.base_task import BaseTask
from prospect.tasks.analyse_profile_task import AnalyseProfileTask

folder = sys.argv[1]
snapshot = load(folder)
done = snapshot.tasks.done
ids = sorted(i for i, t in done.items() if t.type in ("OptimiseTask", "InitialiseOptimiserTask"))
BaseTask.idx_count = max(done) + 1
AnalyseProfileTask(snapshot.config, ids).run([done[i] for i in ids])
print("analysed", len(ids), "tasks in", folder)
