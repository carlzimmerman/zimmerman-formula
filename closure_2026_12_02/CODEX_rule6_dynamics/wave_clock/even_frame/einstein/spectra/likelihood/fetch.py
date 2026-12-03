"""Fetch the two public replay inputs, accepting only the pinned byte streams."""
import hashlib
from pathlib import Path
from urllib.request import urlopen

HERE=Path(__file__).resolve().parent
INPUTS={
    'plik_lite_2018_AL.zip':('https://github.com/CobayaSampler/planck_native_data/releases/download/v1/plik_lite_2018_AL.zip',
                             '06304103221bc692e280fb4ac92b9834fd3f6e2e27a7926fed71aadfabc08fe7'),
    'Dl_planck2015fit.dat':('https://raw.githubusercontent.com/heatherprince/planck-lite-py/master/data/Dl_planck2015fit.dat',
                            '9634ebabc2d236484176e0f570f12eb81205b6a284674b7bfb15e2ca705be972'),
}


def main():
    for name,(url,expected) in INPUTS.items():
        path=HERE/name
        if path.exists():
            content=path.read_bytes()
        else:
            with urlopen(url,timeout=45) as response:
                content=response.read(2_000_001)
        if hashlib.sha256(content).hexdigest()!=expected:
            raise ValueError('Content hash mismatch for '+name)
        if not path.exists():
            path.write_bytes(content)
        print('Verified '+name)


if __name__=='__main__':
    main()
