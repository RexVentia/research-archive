# Full-length replay of the hardened certificate

The supplied adaptive.cpp was rebuilt with GCC and assertions enabled. Both original tilts were rerun from the initial vacuum through 146 consecutive quarter steps, writing to new files. No state checkpoint from an earlier run was used. The input and executable hashes, machine architecture, compiler, timings and peak resident memory of the actual solver processes are recorded in replay_report.json. Memory is Linux ru_maxrss in KiB; timings are measured per process while the jobs overlapped.

The comparison covers every byte of both per-particle-number moment tables (including all cumulative errors at every sampled time/site), both progress logs, and the seven final rigorous gap intervals. The signed gaps were regenerated with verify.py from the new moments. The Python timing helper uses os.wait4 and never infers a resource metric from file size or a sampling interval.

To repeat in the main archive's replay subfolder:

~~~sh
g++ -std=c++17 -O3 -march=native -Wall -Wextra ../adaptive.cpp -o adaptive
python time_run.py 4
python time_run.py 2
python verify_replay.py
~~~

The original-run moment tables and logs are in the parent folder. The replay subfolder includes their independently generated copies. The compiler command and full source hash are sufficient to rebuild; the large binary is excluded from the archive. Standard-library file comparisons and SHA-256 checks in verify_replay.py enforce exact agreement.
