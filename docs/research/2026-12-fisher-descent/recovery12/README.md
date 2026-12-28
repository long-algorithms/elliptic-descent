# Fisher 12 · Ninth pairing and explicit 32-descent

[Fisher 16 also has four marked 32-lifts](MARKED32_16.md).

**Replay passed.** The [ninth pairing](SIGN12.md) is +1 on both models. [Four lifts](MARKED32.md) survive above the marked class. The twist still has no certified non-torsion point here.

## Short audit

From the parent Fisher directory with standard Python and Node, run

~~~sh
python3 recovery12/audit_marked12.py
node recovery12/lift12.cjs
~~~

These check the saved branch memberships and the [local solver](LIFTS12.md). See also [the two-entry audit](AUDIT_LIFTS.md).

## Recompute

Work from the same directory with assertions enabled and the earlier calculations through [DESCEND2_12](../DESCEND2_12.md) and [local input checks](../LOCAL8.md) in place. The final inputs [bar2_12.json](../bar2_12.json) and [lastnorm12.json](../lastnorm12.json) are committed.

~~~sh
export PYTHONPATH="$PWD/recovery12:$PWD"
python3 recovery12/check_bar2_12.py
python3 recovery12/lastnorm12.py
python3 recovery12/ninth12.py
python3 recovery12/lift_input12.py
~~~

Compare the [pairing log](ninth12.txt) and [lift log](marked32.txt). The last command regenerates the branch residues and the full result objects, including constants for the unscaled functions. It checks equality to the committed data and runs the independent local checker.

## Optional reconstruction

~~~sh
python3 recovery12/recover_bar2_12.py
cmp bar2_replay.json bar2_12.json
python3 recovery12/recover_lastnorm12.py
cmp lastnorm_replay.json lastnorm12.json
~~~

The section reconstruction used 13 points, two embeddings and 1289 to exponent 16384. The current files have sizes 97807 and 15723 bytes. PARI or lattice reduction choices can change the norm solution. The first, unarchived run had 15527 bytes in the second file. Check exact identities on any replacement. A different choice may require different conic modifiers and new output files. Preserve the committed inputs for fixed replay.
