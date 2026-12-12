import unittest

from clinical_rand_cli.rng import Sha256DRBG, seed_commitment


class Sha256DRBGTests(unittest.TestCase):
    def test_same_seed_same_output(self):
        first = Sha256DRBG("20261212")
        second = Sha256DRBG("20261212")
        self.assertEqual([first.next_u64() for _ in range(20)], [second.next_u64() for _ in range(20)])

    def test_different_seed_differs(self):
        first = Sha256DRBG("alpha")
        second = Sha256DRBG("beta")
        self.assertNotEqual(first.next_u64(), second.next_u64())

    def test_personalization_separates_streams(self):
        first = Sha256DRBG("seed", "site=A")
        second = Sha256DRBG("seed", "site=B")
        self.assertNotEqual(first.next_u64(), second.next_u64())

    def test_known_answer_vector(self):
        drbg = Sha256DRBG("abc")
        self.assertEqual(
            [drbg.next_u64() for _ in range(4)],
            [
                15678730454131431073,
                5717954805110585301,
                6442989190527114920,
                13213463729315836585,
            ],
        )

    def test_known_answer_with_personalization(self):
        drbg = Sha256DRBG("abc", "p")
        self.assertEqual(
            [drbg.next_u64() for _ in range(3)],
            [5730235166571376986, 7997406594080915196, 6135191015564237360],
        )

    def test_next_u64_is_64_bit(self):
        drbg = Sha256DRBG("range")
        for _ in range(100):
            value = drbg.next_u64()
            self.assertGreaterEqual(value, 0)
            self.assertLess(value, 2**64)

    def test_randbelow_range(self):
        drbg = Sha256DRBG("range")
        for n in (1, 2, 3, 7, 1000, 2**40):
            for _ in range(50):
                value = drbg.randbelow(n)
                self.assertGreaterEqual(value, 0)
                self.assertLess(value, n)

    def test_randbelow_one(self):
        self.assertEqual(Sha256DRBG("x").randbelow(1), 0)

    def test_randbelow_invalid(self):
        with self.assertRaises(ValueError):
            Sha256DRBG("x").randbelow(0)
        with self.assertRaises(ValueError):
            Sha256DRBG("x").randbelow(-3)

    def test_shuffle_is_permutation(self):
        drbg = Sha256DRBG("shuffle")
        items = list(range(20))
        drbg.shuffle(items)
        self.assertEqual(sorted(items), list(range(20)))

    def test_shuffle_deterministic(self):
        first = list(range(20))
        second = list(range(20))
        Sha256DRBG("shuffle").shuffle(first)
        Sha256DRBG("shuffle").shuffle(second)
        self.assertEqual(first, second)

    def test_shuffle_empty_and_single(self):
        empty = []
        Sha256DRBG("x").shuffle(empty)
        self.assertEqual(empty, [])
        single = ["only"]
        Sha256DRBG("x").shuffle(single)
        self.assertEqual(single, ["only"])

    def test_choice_membership(self):
        values = ["a", "b", "c"]
        drbg = Sha256DRBG("choice")
        for _ in range(50):
            self.assertIn(drbg.choice(values), values)

    def test_choice_empty(self):
        with self.assertRaises(ValueError):
            Sha256DRBG("x").choice([])

    def test_weighted_choice_membership(self):
        drbg = Sha256DRBG("weighted")
        counts = [0, 0, 0]
        for _ in range(3000):
            counts[drbg.weighted_choice([1, 2, 3])] += 1
        self.assertTrue(all(count > 0 for count in counts))
        self.assertGreater(counts[2], counts[0])

    def test_weighted_choice_invalid(self):
        with self.assertRaises(ValueError):
            Sha256DRBG("x").weighted_choice([])
        with self.assertRaises(ValueError):
            Sha256DRBG("x").weighted_choice([1, 0])
        with self.assertRaises(ValueError):
            Sha256DRBG("x").weighted_choice([1, -1])

    def test_seed_commitment_stable(self):
        self.assertEqual(seed_commitment("20261212"), seed_commitment("20261212"))

    def test_seed_commitment_int_and_string_agree(self):
        self.assertEqual(seed_commitment(20261212), seed_commitment("20261212"))

    def test_seed_commitment_known_value(self):
        self.assertEqual(
            seed_commitment("20261212"),
            "9e77035a513dcc39181b7c7e1c53acc40a8aba243b5df327a33622f8e055eef7",
        )

    def test_seed_commitment_differs(self):
        self.assertNotEqual(seed_commitment("a"), seed_commitment("b"))

    def test_block_boundary_crossing(self):
        drbg = Sha256DRBG("boundary")
        values = [drbg.next_u64() for _ in range(40)]
        self.assertEqual(len(set(values)), 40)


if __name__ == "__main__":
    unittest.main()
