# VKZ2 stage 2: data manifest

The cubes are not in the repository. They sit in a cache outside git and can be fetched again from the URLs
below and checked against the sums.

## HALOGAS DR1 high-resolution cubes

Source: Zenodo record 3715549 (DOI 10.5281/zenodo.3715549, v2, CC-BY-4.0).
Each URL has the form `https://zenodo.org/records/3715549/files/<file>`. The md5 sums equal those in the record.

| galaxy | file | bytes | md5 |
|---|---|---|---|
| NGC 891 | NGC0891-HR-cube.fits | 788575680 | 5fdb044b771537f45124d2751d046945 |
| IC 2233 = UGC 4278 | UGC4278-HR-cube.fits | 415281600 | 4943644472f0f2e8d0e97e9b34e5c83e |
| NGC 5023 = UGC 8286 | NGC5023-HR-cube.fits | 289422720 | ac29e70c0b5a36b3941c266b2c935fad |
| NGC 5229 = UGC 8550 | NGC5229-HR-cube.fits | 247481280 | 5da07d199de74041285f20e47c1470a7 |

## Apertif DR1, UGC 1281

The source is observation 191010042, compound beam 39, cube 3. It is uncleaned (dirty) and comes through the
ASTRON VO.

- **Image cube:** `https://vo.astron.nl/getproduct/APERTIF_DR1/191010042_AP_B039/HI_image_cube3.fits`
  - The full file is 2 128 688 640 bytes: 661 x 661 x 1218, big-endian float32, with an 8640-byte header.
  - Only channels 340 to 520 were range-read: bytes 8640 + 340 x 1747684 up to 8640 + 521 x 1747684 - 1.
  - The cached copy is 316330804 bytes, sha256 `bda40011f82b58b78e4cbf36d37cea87f5d19c3b8fdfba7a3f7f907b81201d28`.
  - Fully flagged channels (all zero) are masked in the fit: 344-346, 408-410 and 472-474, which recur every 64
    channels.
- **Dirty beam:** `https://vo.astron.nl/getproduct/APERTIF_DR1/191010042_AP_B039/HI_beam_cube3.fits`
  - One plane was range-read, channel 427, near the galaxy's systemic frequency. It is a half plane, 661 x 1321
    with its centre at (660, 660), big-endian float32.
  - Its sha256 is `deba488e1f8f578fc4dd65e3f02298a4d5b74e55c105eba53349cef8a9026017`.
  - The full plane is rebuilt by point symmetry, P(dx, dy) = P(-dx, -dy), and then used as the convolution kernel in
    both the fit and the mocks.
- **Headers:** 28800 bytes each, as read.
  - Image cube: sha256 `c53450e401a5dd09a2dfadfbbf662faa32f4ebead0c39d11e96a486c0672e199`.
  - Beam cube: sha256 `f31ba21a36c025191ae807a8eab800f22ba78d475f8a8671e901973f4600eaa8`.

## Rotation curves and baryons

The rotation curves and baryons come from SPARC (Lelli, McGaugh & Schombert 2016): the rotmod files and the
table-1 RHI values. They are read through the QX8 helpers already in the repository.

## Not used

A 3DBarolo binary was downloaded to the cache but never run (criteria F0). Its sha256 begins `2a8ee496`.
