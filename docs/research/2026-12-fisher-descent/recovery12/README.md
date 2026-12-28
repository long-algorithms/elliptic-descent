# Recovery of the Fisher 12 ninth sign

**Pending replay.** The compute session disconnected after separate successful checks and during the integrated test. These are reconstructed scripts and notes, not the exact tested files. The final generated JSON files did not reach GitHub. The [last verified input](../DESCEND2_12.md) and earlier certificates are intact. See [the calculation](SIGN12.md) and [last descent](BAR2_12.md). No rank or priority claim.

For recovery, work in a fresh copy of the parent Fisher directory with all earlier generators run through DESCEND2_12. Keep any surviving workspace files separate. In that copy, from its top level use

~~~sh
export PYTHONPATH="$PWD/recovery12:$PWD"
python3 recovery12/recover_bar2_12.py
cp -n bar2_replay.json bar2_12.json
python3 recovery12/check_bar2_12.py
python3 recovery12/recover_lastnorm12.py
cp -n lastnorm_replay.json lastnorm12.json
python3 recovery12/lastnorm12.py
~~~

The original generated file lengths with Python json.dump(indent=1) and no trailing newline were 97807 bytes for bar2_12.json and 15527 for lastnorm12.json. Different PARI or LLL choices can alter the latter, the scalar normalization and the exceptional primes. Validate identities even if lengths match. The first generator used 1289 to exponent 16384, 13 points and two embeddings. The second used a denominator ideal, a short multiplier and three-space restriction. Save the resulting exact certificates and rerun the full proof before upgrading the status.
