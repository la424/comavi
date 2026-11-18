from __future__ import annotations

import unittest

from comavi.annotations import (
    GPN_STAR_RELEASE_MANIFEST_SHA256,
    GPN_STAR_REMOTE_SENTINELS,
    GPN_STAR_SCORE_SETS,
    GPN_STAR_SENTINEL,
)


class GPNStarReleaseContractTests(unittest.TestCase):
    def test_every_human_score_set_has_its_own_remote_sentinel(self) -> None:
        score_set_names = {item.short_name for item in GPN_STAR_SCORE_SETS}
        self.assertEqual(set(GPN_STAR_REMOTE_SENTINELS), score_set_names)
        for name, sentinel in GPN_STAR_REMOTE_SENTINELS.items():
            self.assertEqual(sentinel.score_set_short_name, name)
            self.assertEqual(sentinel.position_1based, sentinel.coordinate_min)
            self.assertLess(sentinel.coordinate_min, sentinel.coordinate_max)
            self.assertGreater(sentinel.shard_rows, 0)
            self.assertGreater(sentinel.shard_size, 0)
            self.assertEqual(len(sentinel.shard_sha256), 64)

    def test_published_exact_example_is_vertebrate_not_mammalian(self) -> None:
        self.assertEqual(GPN_STAR_SENTINEL["score_set"], "vertebrate")
        self.assertEqual(GPN_STAR_SENTINEL["pos"], 5_010_065)
        self.assertEqual(
            GPN_STAR_REMOTE_SENTINELS["vertebrate"].coordinate_min,
            5_010_065,
        )
        self.assertEqual(
            GPN_STAR_REMOTE_SENTINELS["mammalian"].coordinate_min,
            5_010_129,
        )
        self.assertEqual(
            GPN_STAR_REMOTE_SENTINELS["primate"].coordinate_min,
            5_010_129,
        )

    def test_release_manifest_identity_is_pinned(self) -> None:
        self.assertEqual(
            GPN_STAR_RELEASE_MANIFEST_SHA256,
            "4c118ecd2deeeaa43b5a1cc6f90c510183a2feda9ba47862201437ec28f4033e",
        )


if __name__ == "__main__":
    unittest.main()
