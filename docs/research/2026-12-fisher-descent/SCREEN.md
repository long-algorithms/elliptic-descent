# Screening the rational rank-four list for quadratic rank six

27 December 2026

**Four of 25 twists remain candidates after [higher descent on the nine initial survivors](NINE.md).** This is a search filter on one list of rational curves. It proves no new record. Each surviving bound still permits a twist rank below two.

The [input data](curves10.json) contain the two coefficients and four rational abscissas per row from [Andrej Dujella’s rank-four list for cyclic torsion of order ten](https://web.math.pmf.unizg.hr/~duje/tors/z10.html), in page order on the date above. The model is $y^2+xy=x^3+a_4x+a_6$. The curve used in the [seventh pairing](THETA7.md) is row 7.

## Filter and evidence

[search10.py](search10.py) checks the curve equations and the four independent reductions modulo three on each curve, and bounds the rank by four using the quadratic-algebra 2-descent in [quadratic_descent.py](quadratic_descent.py). For the translated equation $Y^2=X(X^2+AX+B)$ it takes $d$ to be the squarefree representative of $A^2-4B$. This field supplies the remaining 2-torsion. The rational cyclic group of order ten then gives a subgroup $C_2\times C_{10}$. The code finds two distinct split primes of good reduction whose group orders have gcd 20, with neither prime dividing the other group order. Injectivity on torsion of order prime to the residue characteristic gives equality.

The rank over $\mathbf Q(\sqrt d)$ is four plus the rational rank of the twist with coefficients $(dA,d^2B)$. The two constructions of each twist are compared on minimal models. The first bound in the table is the 2-Selmer dimension minus one. This removes eight cases. For the 16 other rows above that threshold besides row 7, the extra screen uses the second output of PARI 2.15.4 `ellrank` at effort zero. It lowers the upper bound below two on seven more rows. Those seven exclusions rely on PARI’s rank routine, with no separate higher-pairing certificate here. Row 7 uses our explicit obstruction. The root number is a diagnostic only.

~~~sh
python3 search10.py
python3 search10.py --pairings
~~~

Use the [separate replay](THETA7.md) for row 7. The optional PARI run can be slow and its searches may use different auxiliary choices. All bounds below concern the **twist**.

| Row | $d$ | Root number | First bound | Latest bound | Status |
|---:|---:|---:|---:|---:|---|
| 1 | 2962854953041 | +1 | 0 | 0 | Below target |
| 2 | 55325286553 | -1 | 1 | 1 | Below target |
| 3 | 1242408188659 | +1 | 2 | 2 | [8-covering](NINE.md) |
| 4 | 1065333545 | +1 | 2 | 0 | Below target |
| 5 | 1193609292799 | +1 | 2 | 0 | [Fourth pairing](NINE.md) |
| 6 | 431209253497 | -1 | 3 | 1 | [Cassels–Tate](NINE.md) |
| 7 | 1646853330721 | +1 | 2 | 0 | Seventh pairing |
| 8 | 12058163477710 | -1 | 1 | 1 | Below target |
| 9 | 4472286585789 | +1 | 2 | 0 | Below target |
| 10 | 18327029514105 | -1 | 1 | 1 | Below target |
| 11 | 2059216626531 | +1 | 0 | 0 | Below target |
| 12 | 828680528299 | +1 | 2 | 2 | [8-covering](NINE.md) |
| 13 | -1605262625535 | +1 | 4 | 2 | [Opposite pairing and 8-covering](NINE.md) |
| 14 | -13960317834503 | -1 | 1 | 1 | Below target |
| 15 | -140843918670335 | +1 | 2 | 0 | [Fifth pairing](NINE.md) |
| 16 | 288950584484881 | +1 | 2 | 2 | [8-covering](NINE.md) |
| 17 | 68533521897 | +1 | 2 | 0 | Below target |
| 18 | 67167181251247 | -1 | 3 | 1 | Below target |
| 19 | -735102610552871 | -1 | 3 | 1 | [Cassels–Tate](NINE.md) |
| 20 | 4789738309144558 | -1 | 1 | 1 | Below target |
| 21 | 2104063709626690 | +1 | 2 | 0 | Below target |
| 22 | -16465797612729839 | +1 | 2 | 0 | [Fifth pairing](NINE.md) |
| 23 | -714916168703681 | -1 | 1 | 1 | Below target |
| 24 | 424339542519214 | +1 | 2 | 0 | Below target |
| 25 | -6249916146753111 | +1 | 2 | 0 | Below target |

The four remaining rows are **3, 12, 13 and 16**. The [higher-descent audit](NINE.md) gives the subsequent pairings, the exact 8-Selmer groups for seven of the nine initial survivors and the consequences of assuming strong BSD.
