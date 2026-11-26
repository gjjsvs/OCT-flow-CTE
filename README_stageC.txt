Stage C Monte Carlo files - copy all into
D:\users\Gijs\Flow\Split-step OCT decorrelation simulation (GPU)\   (overwrite ehf_core.py and mc_transport.py)

New:      phasefn.py, mc_stageC.py, run_mc_stageC.bat
Changed:  ehf_core.py      optional vplane= in curve() (plane-velocity fix); default unchanged
          mc_transport.py  optional pf= (phase function) and mua= (absorption); defaults reproduce stage B exactly
Optional: keep the old ehf_core.py / mc_transport.py as *_stageB.py before overwriting.

Run run_mc_stageC.bat; output in results_mcC\ (SUMMARY_mc_stageC.md, mc_stageC.png, mc_stageC_g1.png, mc_stageC_pf.png).
