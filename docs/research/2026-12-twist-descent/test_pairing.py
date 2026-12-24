"""Run in the research directory after compiling the two transcripts."""

import json, unittest
from unittest.mock import patch


import pairing as ct
from audit_pairing import table
from shortlist import fiber, sieve, direct
from bench import A


def load(n):
    with open(f"ct{n}.json") as f:
        return json.load(f)


class TestPairing(unittest.TestCase):
    def test_invalid(self):
        g = load(4)
        for mask in (-1, True, 1 << 30):
            with self.assertRaises(ValueError):
                ct.evaluate(g, mask)
        v = g["vertices"]
        for ps in ([2521, 2521], [17], [7], [9], [431], []):
            with self.assertRaises(ValueError):
                ct.observe(A, v, ps)
        with self.assertRaises(ValueError):
            ct.observe(A, [7, 47], ct.directions(A, [7, 47], 1))
        with patch.object(ct, "oracle", return_value=4):
            with self.assertRaisesRegex(ValueError, "ambiguous"):
                ct.reconstruct(dict(model=A, vertices=v, observations=[[1, 0]]))
        with patch.object(ct, "oracle", side_effect=[4, 0]):
            with self.assertRaises(ArithmeticError):
                ct.reconstruct(
                    dict(model=A, vertices=v, observations=[[1, 0], [2521, 1]])
                )

    def test_holdouts(self):
        from validation import recover

        with open("heldout.json") as f:
            data = json.load(f)
        for n, k in [(4, 128), (6, 40)]:
            g = load(n)
            tests = data[str(n)]
            self.assertEqual(len(set(m for m, _ in tests)), k)
            recover(g, tests)
            g["constant"] ^= 1
            with self.assertRaises(ArithmeticError):
                recover(g, tests)

    def test_tables(self):
        for n in [2, 4, 6]:
            self.assertEqual(list(ct.ranks(n)), table(n))

    def test_radical(self):
        for n in (4, 6):
            g = load(n)
            for mask in (0, 1, 3, 7, 31, 232, 32767, (1 << 30) - 1):
                a = ct.evaluate(g, mask)
                vs = a["radical"]
                self.assertEqual(len(vs), a["rank_upper"])
                span = {0}
                for x in vs:
                    self.assertNotIn(x, span)
                    self.assertTrue(
                        all((r & x).bit_count() % 2 == 0 for r in a["rows"])
                    )
                    span |= {y ^ x for y in span}

    def test_fiber(self):
        g = load(6)
        t, bs = fiber(g)
        masks = {t}
        for b in bs:
            masks |= {m ^ b for m in masks}
        self.assertEqual(len(masks), 32768)
        values = []
        for m in masks:
            a = ct.evaluate(g, m)
            self.assertEqual(a["sel4"], [4] * 6)
            values.append(a["d"])
        self.assertEqual(min(values), ct.distribution(g)["least_zero_d"])

    def test_scores(self):
        g = load(6)
        results = sieve(g, 200)
        for score, mask in results[::257]:
            self.assertAlmostEqual(
                score, direct(g, ct.evaluate(g, mask)["d"], 200), places=10
            )


if __name__ == "__main__":
    unittest.main()
