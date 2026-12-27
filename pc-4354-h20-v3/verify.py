"""Driver for certified verification of HPS1 minimal-pseudospin certificates.

Compiles the pure-integer kernel `gram_i64.cpp` and the IEEE-754 FE_UPWARD
verifier `verify_ps.cpp` into a temporary directory strictly outside the
release tree (zero writes inside the release directory), checks certificate
headers (and, in default suite mode, exact SHA-256 digests), pipes candidate
factors from the untrusted `propose_ps.py` into `verify_ps`, checks exact
rational interval coverage for (0, U_1] and [U_0, +inf), and returns:
  0  VERIFIED
  1  NOT VERIFIED
  2  invalid CLI arguments

Contains zero floating-point arithmetic in this driver; all certified
arithmetic runs inside `verify_ps` (FE_UPWARD) and `gram_i64` (exact int64),
and all header and interval-union checks use exact Python integers/Fraction.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from fractions import Fraction
import hashlib
import lzma
import os
import re
import shutil
import stat
import struct
import subprocess
import sys
import tempfile
import threading

# Release builds pin these constants to the headline theorem so bare
# `python3 -I -B -W error verify.py` rejects missing, tampered, weakened, or
# gapped certificate suites.
# Each entry:
#   (label, rel_xz, xz_sha256_hex, rel_parts, raw_sha256_hex, mode, max_L0)
# `rel_xz` is the relative path of the complete .hps1.xz file and
# `xz_sha256_hex` is its SHA-256 (matching the concatenation of `rel_parts`
# when split). `rel_parts` is () for unsplit certificates, or a tuple of
# (f"{rel_xz}.partNN", part_sha256_hex) pairs (NN = 00, 01, ...) for split
# certificates; suite mode accepts either the unsplit `rel_xz` or the full
# split `rel_parts` (and verifies both if both are present), checking every
# part digest, the complete/reassembled XZ digest, and `raw_sha256_hex`.
DEFAULT_MANIFEST = (
    (
        "weak_0_2o5",
        "certs/weak_0_2o5.hps1.xz",
        "b98a7bb61861c863ef186cfdc3603a8227c82f04a471b3b52a818abb6f8fa974",
        (),
        "36006f2d454f2f15ea5da02ee74fdb32abe8e721365e12c47f9a1b47f46b3b07",
        2, 132,
    ),
    (
        "weak_2o5_3o5",
        "certs/weak_2o5_3o5.hps1.xz",
        "62e152a3bfdd27efe039f5c9a92c7921abd623dfd99f202045780e2416c881ae",
        (),
        "7027897c6db86720febc38e6a9ce8b7e30c7e1eda1739c1ca0965d2186413d4b",
        1, 128,
    ),
    (
        "weak_3o5_3o4",
        "certs/weak_3o5_3o4.hps1.xz",
        "ef4fa34e9272c82eb551f9bd3851d56c09158d96440ebad9db7d371028ed43a3",
        (),
        "7abf887575a68eb6b7899a8386030045c6d25f0b3cab7e8bc8397f6c280d146b",
        1, 124,
    ),
    (
        "weak_3o4_1",
        "certs/weak_3o4_1.hps1.xz",
        "098a9c3d397748563e957d507b3b2b6718d8ca2fa0cac2f7b93b6e5f2ec57133",
        (),
        "18c8dfc022bae58be8c90e40b99ba0d7084acd214257a584e1d2298b0825b80a",
        1, 100,
    ),
    (
        "mid_1_13o10",
        "certs/mid_1_13o10.hps1.xz",
        "6872157ed5b5e9bbadbd85e353c814729bc2f8643c5a5ba506021a1b74c7127c",
        (),
        "a0f35bcdc7b0d589e20dec0d3441fcdf9eedd85a0c572251149fc80fdc52b989",
        1, 100,
    ),
    (
        "mid_13o10_8o5",
        "certs/mid_13o10_8o5.hps1.xz",
        "376d57967a0c9ac265209c5fbb10e070d924f4cbe948ff951fe2b0529158098a",
        (),
        "6b3651136b8de3833195b1f5d18aa6d4bb2e4957f18e000be53eb4ddc4110871",
        1, 100,
    ),
    (
        "mid_8o5_19o10",
        "certs/mid_8o5_19o10.hps1.xz",
        "c9f3503cb7d741d5689e593c6e42aca2876214b1f6cda2d112441af5914ff29a",
        (),
        "a0e31f3c38cb8eb91cb7aae422b8810f97dadeea067e892d33d8d7f412891b7c",
        1, 96,
    ),
    (
        "mid_19o10_11o5",
        "certs/mid_19o10_11o5.hps1.xz",
        "90544c9ee302cdf9e9922d09e6c61448e950988f8cd9aab0b7c37b063b083cab",
        (
            ("certs/mid_19o10_11o5.hps1.xz.part00", "0134b902b89425da2e7875fb2d255b60023ffdc852f1ea53dc40133139ccaf0b"),
            ("certs/mid_19o10_11o5.hps1.xz.part01", "e9b4b94081f9b75ca4fba8d8f139bed16123bef5135f68850340f20eb51b67b0"),
        ),
        "80966e74e5470b76a560cb04b02fc7c0a9a269c164731d06561e639892aeb36d",
        1, 68,
    ),
    (
        "mid_11o5_12o5",
        "certs/mid_11o5_12o5.hps1.xz",
        "819e5518fbdb6ca0b93b990b934914c7895759a03e391715bf192d213b5c2dd2",
        (
            ("certs/mid_11o5_12o5.hps1.xz.part00", "f13ff0a9852c169beb0d05859babe30708b943c51ecd29f554bbfd1988909244"),
            ("certs/mid_11o5_12o5.hps1.xz.part01", "b19f15b416e22d5f5cecd09de4ca857b779be926cb59dc84281b8d1d95e6c8a7"),
        ),
        "e9e20e6a05c4f62e6fdf87e89af89cbbb35530bad5d61bd3888587c4188dbe1b",
        1, 68,
    ),
    (
        "mid_12o5_13o5",
        "certs/mid_12o5_13o5.hps1.xz",
        "ca92929daa482e46462ba5c323a83f11c73949113efefa95687177eee2a8ac58",
        (
            ("certs/mid_12o5_13o5.hps1.xz.part00", "c6155ea98b7c4ec3aebe2106de0a0380faadaa799903a4e2a661e13f8d36973e"),
            ("certs/mid_12o5_13o5.hps1.xz.part01", "1254a0f55409fb9bcf18a78929b0b9860175beb6cc10ba8e76040491f0c1294f"),
        ),
        "4567635e1202aba25993a7ad87a4b93e66e75b7d003d2b1228df534b3a7ed30e",
        1, 68,
    ),
    (
        "mid_13o5_14o5",
        "certs/mid_13o5_14o5.hps1.xz",
        "da6ce3434b1e052e138d99b904d2b9ab8d9d3a1eb37544bc09e62b5edeff99d9",
        (
            ("certs/mid_13o5_14o5.hps1.xz.part00", "191f7f1bdbf8945ba392209acdbac4da4bf831792742bd73a0932d62f4fed77f"),
            ("certs/mid_13o5_14o5.hps1.xz.part01", "0d1a9c5b7ba5d2f9d6a1d7ac3b39ed9edd2f54c8f472a816e507a36d0353c4f7"),
        ),
        "1090536a15818144ef8e604e748221ad148622e37116af78f8e1189a58c33d5f",
        1, 68,
    ),
    (
        "mid_14o5_3",
        "certs/mid_14o5_3.hps1.xz",
        "1dd70dca3acc6f104a2bc6a96e7a9280e19d6dd48dbe9284247f4583bcaef40e",
        (
            ("certs/mid_14o5_3.hps1.xz.part00", "fdfb94760b8097e5ed5fa321031e5a91621954c9fcfc0b1cb3f7ff82466da7c5"),
            ("certs/mid_14o5_3.hps1.xz.part01", "6a3fa78be170e848da162f4b772bed544155deb34903398c3a057368a8f442d4"),
        ),
        "ed093654e800cb883c3cea9b43c88d539340fb6e0de9bea160ae915f648bf571",
        1, 128,
    ),
    (
        "mid_3_16o5",
        "certs/mid_3_16o5.hps1.xz",
        "8ed7419fdaa170a6e1883687e10757eb0bd5a973b9f35412b4dbc519b27edc6b",
        (
            ("certs/mid_3_16o5.hps1.xz.part00", "5574a17693cb85071f44223c03f2aa011b56b52e654195005a58679c638eb115"),
            ("certs/mid_3_16o5.hps1.xz.part01", "8afee4f909e2fd7a4f8f511fe37ac254ff5ef435094a5164393a0212467d52b3"),
        ),
        "1e9e12773b8a67cb092499d694a60a046befe5125c57bb8dd23fd221a5f2c494",
        1, 128,
    ),
    (
        "mid_16o5_17o5",
        "certs/mid_16o5_17o5.hps1.xz",
        "3ac760c5bd3a814bc916191150690b5178d49272e89f92e2ee330d00034303a2",
        (
            ("certs/mid_16o5_17o5.hps1.xz.part00", "7c2d299638fb3a1db4560beda79dca28e2e23dffd265757b47d97fcf89965e4e"),
            ("certs/mid_16o5_17o5.hps1.xz.part01", "cd52b26b28b6bba628cb016394b1583d46e8bef90f589029e0a11087011bda48"),
        ),
        "937e0c278546fa7abfedfe04ba3434c9dbe623b2378ac065fd4d170818e4d09b",
        1, 128,
    ),
    (
        "mid_17o5_18o5",
        "certs/mid_17o5_18o5.hps1.xz",
        "04800b8949253bcaee43ef07d4be4c98ed508559b099f3a208abb8168145a6f2",
        (
            ("certs/mid_17o5_18o5.hps1.xz.part00", "bbdb9779755e36e83ebee24e8310a4399295d1b28512e2aa74f5f8a452ee4f15"),
            ("certs/mid_17o5_18o5.hps1.xz.part01", "50cc14d43f21c901be196602f2d59b0dbf8331d6ead9cd3c8f9fc2e245590a85"),
        ),
        "004f72096449d63b1b7b6554a0828cfbc94d3962ea61354dd302bdd430f6f020",
        1, 128,
    ),
    (
        "mid_18o5_19o5",
        "certs/mid_18o5_19o5.hps1.xz",
        "a22d50dbd692ce0a4b57a09df7de978535cb73eafc997dc387b3ebfc4d9aff34",
        (
            ("certs/mid_18o5_19o5.hps1.xz.part00", "fc38d356e79ddb509f2dd2fe6241a74a589bfc85846e59f5819d52102d55abce"),
            ("certs/mid_18o5_19o5.hps1.xz.part01", "d81c0607ec10930dfdbae6d35de8b05dcd8a1141c24940511f8287c22965782d"),
        ),
        "d7a8f042ef4a1c917b30575a82fe5a5dedaaee245c9c495cd057b5c4fc175873",
        1, 128,
    ),
    (
        "mid_19o5_4",
        "certs/mid_19o5_4.hps1.xz",
        "7b0b037b74be39c54e729e0416fe61c46c37a177e9bb9bdad9844b92c864668a",
        (
            ("certs/mid_19o5_4.hps1.xz.part00", "9cf7e45b1e2d5b0029fe84c029e875a2cdef622090a1d9e48398fa44b8c0abf6"),
            ("certs/mid_19o5_4.hps1.xz.part01", "5182c016861083e2fb750c9f51250f934d7491991cd8e416f33d53261624a832"),
        ),
        "c2cb29e11b81e0768fef8513abf20faf68ac6af07185d072038dac77c5280bc7",
        1, 68,
    ),
    (
        "strong_4_21o5",
        "certs/strong_4_21o5.hps1.xz",
        "c58a8c052b68869546f8c8da270b9c680126b0ad6e3169645405358adb348cf1",
        (
            ("certs/strong_4_21o5.hps1.xz.part00", "62840392cff30d5e1e0c492c9658f936c5be32de92de75005ee10f2dbd7a6d5f"),
            ("certs/strong_4_21o5.hps1.xz.part01", "61a93b50b4f1df178bf87799dba8882e53ad3fb4077a99338d6b4103a7adc911"),
        ),
        "26e50bed8484f3ec6447b927530859732d3595d76ebdba36b33ad4325af86eec",
        1, 68,
    ),
    (
        "strong_21o5_22o5",
        "certs/strong_21o5_22o5.hps1.xz",
        "ead2c80b13fad941bdefd4b023bbe0e7b7caa551e6d809460349e21f14658ce4",
        (
            ("certs/strong_21o5_22o5.hps1.xz.part00", "43dd16071db2de5a7a4b1efe1cd8257aa9f9d80934f88ddefb8bfac26b6dca23"),
            ("certs/strong_21o5_22o5.hps1.xz.part01", "dd3d63919e796b37b23f6a119c033ffc0e2baa4c39da46e957c201f5a477c669"),
        ),
        "be0bb9821c7b898409dd483d179b04a0fe76b958d137c0202d9d1b70fe20060b",
        1, 68,
    ),
    (
        "strong_22o5_23o5",
        "certs/strong_22o5_23o5.hps1.xz",
        "58ac112a3a2697edeaee2ce8fea9d2c29a6fa2a0cda016ac4e1c94479f283ccf",
        (),
        "92f6f574e063e8ef5f601cd0190cb854e9537267b8e5bb3adf12d3f29d976ffd",
        1, 68,
    ),
    (
        "strong_23o5_49o10",
        "certs/strong_23o5_49o10.hps1.xz",
        "c328e925a12c55db54580d4c825e34ff4cf6b0e2568e57f213ea91422a254383",
        (),
        "eb6009339bd5997ac43d0bbccd0c760a8072fbc8d4d814e1e4710d859c1e5cf3",
        1, 68,
    ),
    (
        "strong_49o10_26o5",
        "certs/strong_49o10_26o5.hps1.xz",
        "42951607f0d71bfeb2e68a20c9095af8cbeffafd32a34b0e5b58596ec9b74ff1",
        (),
        "27d6a6d8c891e13e96ca812c62c29db5fe0d0449442e58bf974c41d0d2d6490f",
        1, 68,
    ),
    (
        "strong_26o5_11o2",
        "certs/strong_26o5_11o2.hps1.xz",
        "7a4e38d40df33507ef8957fa2aa62f104e9041e9f3eafe2aede962f4ed56bc28",
        (),
        "8e4327ecbd5d8e821c37336f8f32a85404ede0e517cc319c1ea323cf4db2019d",
        1, 68,
    ),
    (
        "strong_11o2_57o10",
        "certs/strong_11o2_57o10.hps1.xz",
        "f698df7ef7090298933739ed72d8c3d0817856cbe5a84c5d5e37b7c182a725b7",
        (),
        "0da350c19bf28f1156d3eae9b714fcc7cedf8e8851f634a10674091c68bb896f",
        1, 68,
    ),
    (
        "strong_57o10_61o10",
        "certs/strong_57o10_61o10.hps1.xz",
        "309a0fcd0cc1104b5d171449a92a383eedb9cbe4efb76f5a77cf2f9c11d2f639",
        (),
        "5b1f02858f5f9795c202a97ef799b766bc4c02a60ab419c2aea9580202d3bba5",
        1, 68,
    ),
    (
        "strong_61o10_13o2",
        "certs/strong_61o10_13o2.hps1.xz",
        "ca4cb7bc502dc843e5a1df543985efc63d5140e14904e6b8b3409f5a862a4285",
        (),
        "eb7ee6fbd21b0ed0e1ee0fe815d84a2ccb32339e55d1c457036a3990ce52931b",
        1, 68,
    ),
    (
        "strong_13o2_15o2",
        "certs/strong_13o2_15o2.hps1.xz",
        "9886b6cd9c17d0701e8c21d7058584bc5bd3d590612bb005e6ea1682a68e4c4d",
        (),
        "d0f385bee96418dfde36e5d429c6077c8a009887841feb6517c3731d82b9d5c4",
        1, 68,
    ),
    (
        "strong_15o2_9",
        "certs/strong_15o2_9.hps1.xz",
        "8f5f87d078b0ee4e7a030395e3a995a92a59bea481fd7cb7802aea0dc4940e72",
        (),
        "840dc4622386c80525197d8b8dd4ead02b02cc3cd7a79936feff24f843852147",
        1, 68,
    ),
    (
        "strong_9_10",
        "certs/strong_9_10.hps1.xz",
        "2e85e971d12c4077c8eb244a5e176361688f0ed3caf59b97f31eb6574ba86d14",
        (),
        "5f238876b851ad1348e2b3ea800b959413c9c6c3163e5b19afaf282542f324a1",
        1, 68,
    ),
    (
        "strong_10_inf",
        "certs/strong_10_inf.hps1.xz",
        "c403da7d086ab9053493b4249ba8b26d898709bd34d7e8a4f3754435170bd68f",
        (),
        "a7e790b19dc37e4794f26848ea8c564ac1e5b7d689aa1ed06cb7f935b23bf4f9",
        1, 64,
    ),
)
DEFAULT_NCAP = (7, 8)
DEFAULT_WEAK_U1 = (4, 1)
DEFAULT_WEAK_MAX_L0 = 132
DEFAULT_STRONG_U0 = (4, 1)
DEFAULT_STRONG_MAX_L0 = 68

MAX_COMP_BYTES = 1024 * 1024 * 1024       # 1 GiB total compressed per cert
MAX_DECOMP_BYTES = 2 * 1024 * 1024 * 1024 # 2 GiB uncompressed .hps1 per cert
XZ_MEMLIMIT = 128 * 1024 * 1024           # 128 MiB LZMA2 decoder limit
MAX_PARTS = 64


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def sanitize(text):
    return "".join(ch if (32 <= ord(ch) < 127 or ch in "\n\t") else "?" for ch in text)


def sanitize_label(text):
    return "".join(ch if 32 <= ord(ch) < 127 else "?" for ch in text)


def parse_pos_rat(s):
    if len(s) > 80 or not re.fullmatch(r"[1-9][0-9]*(?:/[1-9][0-9]*)?", s):
        raise ValueError("invalid rational")
    parts = s.split("/")
    p = int(parts[0])
    q = int(parts[1]) if len(parts) == 2 else 1
    return p, q


def parse_pos_int(s):
    if len(s) > 30 or not re.fullmatch(r"[1-9][0-9]*", s):
        raise ValueError("invalid integer")
    return int(s)


def _check_regular_file(path, label, max_bytes, forbid_symlink=False):
    if forbid_symlink:
        try:
            lst = os.lstat(path)
        except OSError:
            raise RuntimeError(f"certificate not found: {label}") from None
        require(not stat.S_ISLNK(lst.st_mode),
                f"certificate must not be a symlink: {label}")
        st = lst
    else:
        try:
            st = os.stat(path)
        except OSError:
            raise RuntimeError(f"certificate not found: {label}") from None
    require(stat.S_ISREG(st.st_mode), f"certificate is not a regular file: {label}")
    require(0 < st.st_size <= max_bytes,
            f"certificate size out of bounds: {label}")
    return st.st_size


def sha256_file(path, max_bytes, label, forbid_symlink=False):
    _check_regular_file(path, label, max_bytes, forbid_symlink=forbid_symlink)
    h = hashlib.sha256()
    total = 0
    with open(path, "rb") as f:
        while True:
            chunk = f.read(1 << 20)
            if not chunk:
                break
            total += len(chunk)
            require(total <= max_bytes,
                    f"certificate size exceeds limit: {label}")
            h.update(chunk)
    require(total > 0, f"empty certificate file: {label}")
    return h.hexdigest(), total


def _is_xz_parts(part_paths):
    if len(part_paths) == 1:
        p0 = part_paths[0]
        return p0.endswith(".xz") or p0.endswith(".xz.part00")
    return True


def _is_sha256_hex(s):
    return isinstance(s, str) and re.fullmatch(r"[0-9a-f]{64}", s) is not None


def _check_parts(parts, label, forbid_symlink=False, exp_comp_sha=None):
    """Validate regular-file status, size bounds, and optional SHA-256 of parts."""
    require(1 <= len(parts) <= MAX_PARTS, f"invalid part count for {label}")
    is_xz = _is_xz_parts([p for p, _ in parts])
    if len(parts) > 1:
        for idx, (p, _) in enumerate(parts):
            require(p.endswith(f".xz.part{idx:02d}"),
                    f"invalid split part suffix for {label}")
    cap = MAX_COMP_BYTES if is_xz else MAX_DECOMP_BYTES
    total = 0
    comp_h = hashlib.sha256() if (exp_comp_sha and len(parts) > 1) else None
    single_sha = None
    for p, exp_sha in parts:
        plabel = sanitize_label(os.path.basename(p))
        need_hash = bool(exp_sha) or (exp_comp_sha is not None)
        if need_hash:
            _check_regular_file(p, plabel, cap - total,
                                forbid_symlink=forbid_symlink)
            ph = hashlib.sha256() if (exp_sha or len(parts) == 1) else None
            sz = 0
            with open(p, "rb") as f:
                while True:
                    chunk = f.read(1 << 20)
                    if not chunk:
                        break
                    sz += len(chunk)
                    require(total + sz <= cap,
                            f"certificate size exceeds limit: {plabel}")
                    if ph is not None:
                        ph.update(chunk)
                    if comp_h is not None:
                        comp_h.update(chunk)
            require(sz > 0, f"empty certificate file: {plabel}")
            got_sha = ph.hexdigest() if ph is not None else None
            if exp_sha:
                require(got_sha == exp_sha, f"SHA-256 mismatch for {plabel}")
            if len(parts) == 1:
                single_sha = got_sha
        else:
            sz = _check_regular_file(p, plabel, cap - total,
                                     forbid_symlink=forbid_symlink)
        total += sz
    if exp_comp_sha:
        got_comp = single_sha if len(parts) == 1 else comp_h.hexdigest()
        require(got_comp == exp_comp_sha,
                f"compressed SHA-256 mismatch for {label}")
    return is_xz


class _StoreOnce(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        seen = getattr(namespace, "_seen_opts", None)
        if seen is None:
            seen = set()
            setattr(namespace, "_seen_opts", seen)
        if self.dest in seen:
            parser.error(f"duplicate option: {option_string}")
        seen.add(self.dest)
        setattr(namespace, self.dest, values)


def parse_args(argv):
    p = argparse.ArgumentParser(
        description="Verify HPS1 2D Hubbard minimal-pseudospin certificate(s).",
        add_help=True,
        allow_abbrev=False,
    )
    p.add_argument("--cert", action="append", default=None,
                   help="Verify specific HPS1 certificate file(s) instead of the default suite")
    p.add_argument("--build-dir", action=_StoreOnce, default=None,
                   help="Optional writable parent directory for temporary compiled binaries")
    p.add_argument("--expect-weak-u1", action=_StoreOnce, default=None,
                   help="Require gap-free coverage of (0, p/q] (mode 2, optionally chained with mode 1)")
    p.add_argument("--expect-strong-u0", action=_StoreOnce, default=None,
                   help="Require gap-free mode-1 coverage of [p/q, +inf)")
    p.add_argument("--expect-ncap", action=_StoreOnce, default="7/8",
                   help="Expected n_cap as p/q (default: 7/8)")
    p.add_argument("--expect-max-l0", action=_StoreOnce, default=None,
                   help="Maximum allowed L0 across all checked certificates")
    p.add_argument("--jobs", action=_StoreOnce, default="1",
                   help="Parallel k-point shards per certificate (default: 1)")
    p.add_argument("--cxx", action=_StoreOnce, default="g++", help="C++17 compiler (default: g++)")
    try:
        return p.parse_args(argv)
    except SystemExit as exc:
        code = exc.code if isinstance(exc.code, int) else 2
        if code != 0:
            sys.stdout.write("NOT VERIFIED\n")
        sys.exit(0 if code == 0 else 2)


def compile_verifier(here, tmp, cxx_arg):
    cxx = shutil.which(cxx_arg) or cxx_arg
    gram_o = os.path.join(tmp, "gram_i64.o")
    ver_bin = os.path.join(tmp, "verify_ps")
    cenv = dict(os.environ)
    cenv["TMPDIR"] = tmp
    cenv["TMP"] = tmp
    cenv["TEMP"] = tmp
    # gram_i64.cpp contains zero floating-point operations; -march=native is
    # purely an integer SIMD speedup (fall back to portable -O3 if unsupported).
    c1 = subprocess.run(
        [cxx, "-O3", "-march=native", "-std=c++17", "-fwrapv", "-fno-lto",
         "-Wall", "-Wextra",
         "-c", os.path.join(here, "gram_i64.cpp"), "-o", gram_o],
        capture_output=True, text=True, errors="replace", env=cenv,
    )
    if c1.returncode != 0:
        c1 = subprocess.run(
            [cxx, "-O3", "-std=c++17", "-fwrapv", "-fno-lto",
             "-Wall", "-Wextra",
             "-c", os.path.join(here, "gram_i64.cpp"), "-o", gram_o],
            capture_output=True, text=True, errors="replace", env=cenv,
        )
    require(c1.returncode == 0, "gram_i64.cpp compile failed: " + sanitize(c1.stderr))
    c2 = subprocess.run(
        [cxx, "-O2", "-std=c++17", "-frounding-math", "-ffp-contract=off",
         "-mno-fma", "-mfpmath=sse", "-msse2",
         "-fno-tree-vectorize", "-fno-tree-slp-vectorize", "-fno-lto",
         "-Wall", "-Wextra", "-I", here,
         os.path.join(here, "verify_ps.cpp"), gram_o, "-o", ver_bin],
        capture_output=True, text=True, errors="replace", env=cenv,
    )
    require(c2.returncode == 0, "verify_ps.cpp compile failed: " + sanitize(c2.stderr))
    return ver_bin


def _ibz_count(m, sh):
    """Exact integer count of IBZ(M, sh) = {(h1, h2): sh <= h2 <= h1 <= M, h1 = h2 = sh (mod 2)}."""
    s = 1 if sh else 0
    cnt = (m - s) // 2 + 1
    return cnt * (cnt + 1) // 2


def _read_exact(f, n, label):
    if n == 0:
        return b""
    b = f.read(n)
    require(len(b) == n, f"unexpected EOF in {label}")
    return b


def _skip_exact(f, n, fsize, label):
    require(n >= 0 and f.tell() + n <= fsize, f"unexpected EOF in {label}")
    if n > 0:
        f.seek(n, os.SEEK_CUR)


def scan_block_ibz_counts(path, label):
    """Zero-float scan returning [len(IBZ(M_fine, sh_fine))] for each block."""
    fsize = os.path.getsize(path)
    counts = []
    with open(path, "rb") as f:
        hdr = struct.unpack("<12q", _read_exact(f, 96, label))
        magic, ver, mode = hdr[0], hdr[1], hdr[2]
        nb = hdr[11]
        require(magic == 0x48505331 and ver == 1 and mode in (1, 2), f"bad HPS1 header in {label}")
        require(1 <= nb <= 16, f"invalid n_blocks in {label}")
        if mode == 1:
            (has_eup,) = struct.unpack("<q", _read_exact(f, 8, label))
            require(has_eup == 0, f"unsupported has_eup in {label}")
        else:
            r0, p_shift, _l0_req, _m_quad = struct.unpack("<4q", _read_exact(f, 32, label))
            require(0 <= r0 <= 15 and 0 <= p_shift <= 50, f"invalid R0/p_shift in {label}")
            side = 2 * r0 + 1
            _skip_exact(f, side * side * 8, fsize, label)
        for _ in range(nb):
            (kind, role, n_op, rho_d, m_fine, w, _d_sh, _sc_sh,
             n_d, n_a, m_e, flags) = struct.unpack("<12q", _read_exact(f, 96, label))
            require(kind in (0, 10) and role in (0, 1, 2), f"invalid kind/role in {label}")
            require(1 <= n_op <= 4096 and 0 <= rho_d <= 32, f"invalid N/rho_D in {label}")
            require(4 <= m_fine <= 1024 and 1 <= w <= m_fine, f"invalid M_fine/w in {label}")
            require(m_e == 0 or (2 <= m_e <= 1024), f"invalid M_E in {label}")
            require(0 <= n_d <= 100000000 and 0 <= n_a <= 100000000, f"invalid nD/nA_hint in {label}")
            require(0 <= flags <= 15, f"invalid flags in {label}")
            e_esz = 4 if (flags & 1) else 8
            sh_fine = bool(flags & 2)
            sh_e = bool(flags & 4)
            has_e2 = bool(flags & 8)
            if kind == 10:
                require(m_e == 0 and not (flags & 13), f"kind=10 forbids E_coarse/E_2 in {label}")
            _skip_exact(f, (w + n_op) * 8, fsize, label)
            for _i in range(n_op):
                (nt,) = struct.unpack("<i", _read_exact(f, 4, label))
                require(1 <= nt <= 256, f"invalid n_terms in {label}")
                for _t in range(nt):
                    _cn, cs, _yx, _yy, n_l = struct.unpack("<qibbi", _read_exact(f, 18, label))
                    require(0 <= cs <= 20 and 0 <= n_l <= 4, f"invalid cs/nL in {label}")
                    _skip_exact(f, n_l * 4, fsize, label)
            _skip_exact(f, n_d * 16, fsize, label)
            if kind == 10:
                _skip_exact(f, n_d, fsize, label)
                (n_au2,) = struct.unpack("<q", _read_exact(f, 8, label))
                require(0 <= n_au2 <= 100000000, f"invalid nA_u2 in {label}")
                _skip_exact(f, n_au2 * 8, fsize, label)
            _skip_exact(f, 8 + n_a * 16, fsize, label)
            if m_e > 0:
                for _k in range(_ibz_count(m_e, sh_e)):
                    (rk,) = struct.unpack("<i", _read_exact(f, 4, label))
                    require(0 <= rk <= n_op, f"invalid E rk in {label}")
                    _skip_exact(f, n_op * rk * e_esz, fsize, label)
            if has_e2:
                (m_e2,) = struct.unpack("<q", _read_exact(f, 8, label))
                require(2 <= m_e2 <= 1024 and m_e2 % 2 == 0, f"invalid M_E2 in {label}")
                _skip_exact(f, n_a * 8, fsize, label)
            counts.append(_ibz_count(m_fine, sh_fine))
    return counts


def _is_inside(root_real, path):
    cand = os.path.realpath(path)
    try:
        return os.path.commonpath([root_real, cand]) == root_real
    except ValueError:
        return False


def _select_build_dir(here, arg):
    """Choose a temporary parent directory outside `here` without probing `here`."""
    if arg is not None:
        bd_abs = os.path.realpath(arg)
        require(os.path.isdir(bd_abs), "build-dir does not exist")
        require(not _is_inside(here, bd_abs),
                "build-dir must be outside the release directory")
        require("\n" not in bd_abs and "\r" not in bd_abs,
                "build-dir path must not contain newline characters")
        return bd_abs
    for var in ("TMPDIR", "TEMP", "TMP"):
        val = os.environ.get(var)
        if val:
            require(not _is_inside(here, val),
                    "build-dir must be outside the release directory")
            bd_abs = os.path.realpath(val)
            if os.path.isdir(bd_abs) and os.access(bd_abs, os.W_OK | os.X_OK):
                require("\n" not in bd_abs and "\r" not in bd_abs,
                        "build-dir path must not contain newline characters")
                return bd_abs
    for cand in ("/tmp", "/var/tmp", "/usr/tmp"):
        if not _is_inside(here, cand):
            bd_abs = os.path.realpath(cand)
            if os.path.isdir(bd_abs) and os.access(bd_abs, os.W_OK | os.X_OK):
                return bd_abs
    raise RuntimeError("no writable temporary directory found outside the release directory")


def _decompress_xz_parts(parts, dst_path, label, max_comp, max_decomp,
                         memlimit, exp_raw_sha=None, exp_comp_sha=None):
    """Stream-decompress one XZ stream across 1+ parts with bounded I/O and SHA."""
    dec = lzma.LZMADecompressor(format=lzma.FORMAT_XZ, memlimit=memlimit)
    comp_total = 0
    total = 0
    comp_h = hashlib.sha256() if exp_comp_sha else None
    raw_h = hashlib.sha256() if exp_raw_sha else None
    n_parts = len(parts)
    with open(dst_path, "wb") as df:
        for idx, (src_path, exp_sha) in enumerate(parts):
            plabel = sanitize_label(os.path.basename(src_path))
            part_h = hashlib.sha256() if exp_sha else None
            part_bytes = 0
            with open(src_path, "rb") as rf:
                while True:
                    if dec.needs_input:
                        raw = rf.read(1 << 20)
                        if not raw:
                            break
                        part_bytes += len(raw)
                        comp_total += len(raw)
                        require(comp_total <= max_comp,
                                f"compressed certificate exceeds limit: {label}")
                        if part_h is not None:
                            part_h.update(raw)
                        if comp_h is not None:
                            comp_h.update(raw)
                    else:
                        raw = b""
                    out = dec.decompress(raw, max_length=1 << 20)
                    if out:
                        total += len(out)
                        require(total <= max_decomp,
                                f"decompressed certificate exceeds limit: {label}")
                        if raw_h is not None:
                            raw_h.update(out)
                        df.write(out)
                    if dec.eof:
                        require(not dec.unused_data and not rf.read(1),
                                f"trailing bytes after XZ stream: {label}")
                        require(idx == n_parts - 1,
                                f"trailing part after XZ stream: {label}")
                        require(part_bytes > 0, f"empty certificate part: {plabel}")
                        if part_h is not None:
                            require(part_h.hexdigest() == exp_sha,
                                    f"SHA-256 mismatch for {plabel}")
                        if comp_h is not None:
                            require(comp_h.hexdigest() == exp_comp_sha,
                                    f"compressed SHA-256 mismatch for {label}")
                        if raw_h is not None:
                            require(raw_h.hexdigest() == exp_raw_sha,
                                    f"raw SHA-256 mismatch for {label}")
                        return
            require(part_bytes > 0, f"empty certificate part: {plabel}")
            if part_h is not None:
                require(part_h.hexdigest() == exp_sha,
                        f"SHA-256 mismatch for {plabel}")
    raise RuntimeError(f"truncated XZ stream: {label}")


def _run_piped(prop_cmd, ver_cmd, prop_err_path, env,
               active_procs=None, proc_lock=None, stop_ev=None):
    def _reg(proc):
        if active_procs is not None and proc_lock is not None:
            with proc_lock:
                active_procs.add(proc)
                if stop_ev is not None and stop_ev.is_set():
                    proc.kill()

    def _unreg(proc):
        if active_procs is not None and proc_lock is not None:
            with proc_lock:
                active_procs.discard(proc)

    if stop_ev is not None and stop_ev.is_set():
        return -1, -1, b"", b"", b""
    with open(prop_err_path, "wb") as pef:
        prop = subprocess.Popen(prop_cmd, stdout=subprocess.PIPE, stderr=pef, env=env)
        _reg(prop)
        ver_p = None
        try:
            ver_p = subprocess.Popen(
                ver_cmd, stdin=prop.stdout,
                stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env,
            )
            _reg(ver_p)
            prop.stdout.close()
            v_out, v_err = ver_p.communicate()
        except BaseException:
            if prop.stdout is not None and not prop.stdout.closed:
                prop.stdout.close()
            if ver_p is not None:
                if ver_p.poll() is None:
                    ver_p.kill()
                ver_p.wait()
                _unreg(ver_p)
            if prop.poll() is None:
                prop.kill()
            prop.wait()
            _unreg(prop)
            raise
        _unreg(ver_p)
        if ver_p.returncode != 0 and prop.poll() is None:
            prop.kill()
        try:
            prop.wait(timeout=30)
        except subprocess.TimeoutExpired:
            prop.kill()
            prop.wait()
        _unreg(prop)
    with open(prop_err_path, "rb") as pef:
        p_err = pef.read(65536)
    return ver_p.returncode, prop.returncode, v_out, v_err, p_err


def verify_one(here, tmp, ver_bin, parts, label, exp_ncap, exp_raw_sha=None,
               exp_mode=None, max_l0=None, n_jobs=1, forbid_symlink=False,
               exp_comp_sha=None):
    label = sanitize_label(label)
    is_xz = _check_parts(parts, label, forbid_symlink=forbid_symlink,
                         exp_comp_sha=exp_comp_sha)
    decomp_path = None
    if is_xz:
        decomp_path = os.path.join(tmp, "cert_decomp.hps1")
        _decompress_xz_parts(parts, decomp_path, label, MAX_COMP_BYTES,
                             MAX_DECOMP_BYTES, XZ_MEMLIMIT,
                             exp_raw_sha=exp_raw_sha,
                             exp_comp_sha=exp_comp_sha)
        run_path = decomp_path
    else:
        run_path = parts[0][0]
        if exp_raw_sha and exp_raw_sha != parts[0][1]:
            got_raw, _ = sha256_file(run_path, MAX_DECOMP_BYTES, label,
                                     forbid_symlink=forbid_symlink)
            require(got_raw == exp_raw_sha, f"raw SHA-256 mismatch for {label}")
    with open(run_path, "rb") as f:
        raw = f.read(96)
    require(len(raw) == 96, f"short header in {label}")
    hdr = struct.unpack("<12q", raw)
    magic, ver, mode, uan, uad, ubn, ubd, nln, nld, ncn, ncd, nb = hdr
    require(magic == 0x48505331 and ver == 1 and mode in (1, 2), f"bad HPS1 header in {label}")
    if exp_mode is not None:
        require(mode == exp_mode, f"mode mismatch in {label}")
    require(uan > 0 and uad > 0 and nln >= 0 and nld > 0 and ncd > 0 and nb >= 1, f"invalid header in {label}")
    require(ncn * exp_ncap[1] == exp_ncap[0] * ncd, f"n_cap mismatch in {label}")
    if mode == 1:
        if ubd == 0:
            require(ubn == 0, f"invalid +inf encoding in {label}")
        else:
            require(ubd > 0 and ubn * uad >= uan * ubd, f"invalid U_b in {label}")
    else:
        require(ubd > 0 and ubn >= 0 and nln == 0, f"invalid mode-2 header in {label}")

    env = dict(os.environ)
    env["TMPDIR"] = tmp
    env["TMP"] = tmp
    env["TEMP"] = tmp
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
              "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
        env.setdefault(k, "1")
    prop_py = os.path.join(here, "propose_ps.py")
    if n_jobs == 1:
        v_rc, p_rc, v_out, v_err, p_err = _run_piped(
            [sys.executable, "-I", "-B", prop_py, run_path],
            [ver_bin, run_path],
            os.path.join(tmp, "propose.stderr"),
            env,
        )
    else:
        for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                  "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
            env[k] = "1"
        k_counts = scan_block_ibz_counts(run_path, label)
        sdir = os.path.join(tmp, "shards")
        if os.path.exists(sdir):
            shutil.rmtree(sdir)
        os.mkdir(sdir)
        tasks = []
        for bi, k_tot in enumerate(k_counts):
            ns = min(n_jobs, k_tot)
            for si in range(ns):
                k0 = (si * k_tot) // ns
                k1 = ((si + 1) * k_tot) // ns
                if k0 < k1:
                    sp = os.path.join(sdir, f"b{bi}_s{si:04d}.shard")
                    ep = os.path.join(sdir, f"b{bi}_s{si:04d}.perr")
                    tasks.append((bi, si, k0, k1, sp, ep))

        active_procs = set()
        proc_lock = threading.Lock()
        stop_ev = threading.Event()

        def _abort_all():
            stop_ev.set()
            with proc_lock:
                procs = list(active_procs)
            for pr_obj in procs:
                if pr_obj.poll() is None:
                    try:
                        pr_obj.kill()
                    except OSError:
                        pass

        def _do_shard(t):
            bi, si, k0, k1, sp, ep = t
            return t, _run_piped(
                [sys.executable, "-I", "-B", prop_py, "--shard", run_path,
                 str(bi), str(k0), str(k1)],
                [ver_bin, "--shard", run_path, str(bi), str(k0), str(k1), sp],
                ep, env, active_procs, proc_lock, stop_ev,
            )

        first_err = None
        ok_count = 0
        with ThreadPoolExecutor(max_workers=n_jobs) as ex:
            futs = [ex.submit(_do_shard, t) for t in tasks]
            try:
                for fut in as_completed(futs):
                    (bi, si, k0, k1, _sp, _ep), (sr, pr, so, se, pe) = fut.result()
                    so_s = sanitize(so.decode("utf-8", errors="replace"))
                    se_s = sanitize(se.decode("utf-8", errors="replace"))
                    pe_s = sanitize(pe.decode("utf-8", errors="replace"))
                    if sr != 0 or pr != 0 or so_s.strip() != "SHARD_OK" or se_s:
                        if first_err is None:
                            first_err = (
                                se_s, pe_s,
                                f"shard b{bi}_s{si:04d} [{k0},{k1}) failed on {label} (ver={sr}, prop={pr})",
                            )
                            _abort_all()
                            for other in futs:
                                other.cancel()
                        break
                    ok_count += 1
            except BaseException:
                _abort_all()
                for other in futs:
                    other.cancel()
                raise
        if first_err is not None:
            se_s, pe_s, msg = first_err
            if se_s:
                sys.stderr.write(se_s)
            if pe_s:
                sys.stderr.write(pe_s)
            raise RuntimeError(msg)
        require(ok_count == len(tasks), f"incomplete shard execution on {label}")
        shard_paths = [t[4] for t in tasks]
        list_path = os.path.join(sdir, "shards.txt")
        with open(list_path, "w", encoding="utf-8") as lf:
            for sp in shard_paths:
                lf.write(sp + "\n")
        mp = subprocess.run(
            [ver_bin, "--merge", run_path, list_path],
            stdin=subprocess.DEVNULL, capture_output=True, env=env,
        )
        v_rc, p_rc, v_out, v_err, p_err = mp.returncode, 0, mp.stdout, mp.stderr, b""
        shutil.rmtree(sdir)
    if decomp_path is not None and os.path.exists(decomp_path):
        os.remove(decomp_path)
    out_s = sanitize(v_out.decode("utf-8", errors="replace"))
    err_s = sanitize(v_err.decode("utf-8", errors="replace"))
    perr_s = sanitize(p_err.decode("utf-8", errors="replace"))
    if err_s:
        sys.stderr.write(err_s)
    if v_rc != 0 or p_rc != 0 or err_s:
        if perr_s:
            sys.stderr.write(perr_s)
        for ln in out_s.splitlines():
            if ln.strip() != "VERIFIED":
                sys.stdout.write(ln + "\n")
        raise RuntimeError(f"verifier failed on {label} (ver={v_rc}, prop={p_rc})")

    lines = [ln.strip() for ln in out_s.splitlines() if ln.strip()]
    require(len(lines) > 0 and lines[-1] == "VERIFIED", f"missing VERIFIED marker for {label}")
    if mode == 1:
        ms = re.findall(
            r"^MODE=1 Ua=([0-9]+)/([0-9]+) Ub=([0-9]+)/([0-9]+) nlo=([0-9]+)/([0-9]+) ncap=([0-9]+)/([0-9]+) L0=([0-9]+)(?: |$)",
            out_s, re.M,
        )
        require(len(ms) == 1, f"missing or duplicate MODE=1 summary line for {label}")
        vals = tuple(int(x) for x in ms[0])
        require(vals[:8] == (uan, uad, ubn, ubd, nln, nld, ncn, ncd),
                f"MODE=1 output header mismatch for {label}")
        l0 = vals[8]
        require(l0 >= 4 and l0 % 4 == 0, f"invalid L0={l0} for {label}")
        require(Fraction(nln, nld) <= Fraction(ncn, ncd) - Fraction(2, l0 * l0),
                f"n_lo exceeds n_cap - 2/L0^2 for {label}")
    else:
        ms = re.findall(
            r"^MODE=2 U1=([0-9]+)/([0-9]+) lam=([0-9]+)/([0-9]+) R0=([0-9]+) ncap=([0-9]+)/([0-9]+) L0=([0-9]+)(?: |$)",
            out_s, re.M,
        )
        require(len(ms) == 1, f"missing or duplicate MODE=2 summary line for {label}")
        vals = tuple(int(x) for x in ms[0])
        require((vals[0], vals[1], vals[2], vals[3], vals[5], vals[6])
                == (uan, uad, ubn, ubd, ncn, ncd),
                f"MODE=2 output header mismatch for {label}")
        l0 = vals[7]
        require(l0 >= 4 and l0 % 4 == 0, f"invalid L0={l0} for {label}")
    if max_l0 is not None:
        require(l0 <= max_l0, f"L0={l0} exceeds max {max_l0} for {label}")

    sys.stdout.write(f"--- {label} ---\n")
    for ln in out_s.splitlines():
        if ln.strip() == "VERIFIED":
            sys.stdout.write("CERT_OK\n")
        else:
            sys.stdout.write(ln + "\n")
    sys.stdout.flush()
    if mode == 1:
        return ("m1", Fraction(uan, uad), None if ubd == 0 else Fraction(ubn, ubd), l0)
    return ("m2", Fraction(uan, uad), l0)


def check_weak_cover(m2_list, m1_list, target_u1, max_l0=None):
    """Exact-rational check that (0, U_1a] (mode 2) union [Ua, Ub] (mode 1)
    covers (0, target_u1], returning the smallest achievable max L0."""
    require(len(m2_list) > 0, "no mode-2 certificate to anchor (0, U_1a]")
    cand_l0s = sorted({l0 for _, l0 in m2_list} | {l0 for _, _, l0 in m1_list})
    if max_l0 is not None:
        cand_l0s = [l0 for l0 in cand_l0s if l0 <= max_l0]
    ivs = sorted(m1_list, key=lambda t: (t[0], t[1] is None, t[1] if t[1] is not None else Fraction(0)))
    for cap_l0 in cand_l0s:
        anchors = [u1 for u1, l0 in m2_list if l0 <= cap_l0]
        if not anchors:
            continue
        cur = max(anchors)
        if cur >= target_u1:
            return cap_l0
        for ua, ub, l0 in ivs:
            if l0 > cap_l0:
                continue
            if ub is not None and ub <= cur:
                continue
            if ua > cur:
                break
            if ub is None or ub >= target_u1:
                return cap_l0
            cur = ub
    if max_l0 is not None:
        raise RuntimeError(f"certificates do not cover (0, {target_u1}] with L0 <= {max_l0}")
    raise RuntimeError(f"certificates do not cover (0, {target_u1}]")


def check_strong_cover(m1_list, target_u0, max_l0=None):
    """Exact-rational check that union of [Ua, Ub] covers [target_u0, +inf)."""
    require(len(m1_list) > 0, "no mode-1 certificates for strong-coupling coverage")
    ivs = sorted(m1_list, key=lambda t: (t[0], t[1] is None, t[1] if t[1] is not None else Fraction(0)))
    cur = target_u0
    cur_covered = False
    used_l0 = 4
    reached_inf = False
    for ua, ub, l0 in ivs:
        if max_l0 is not None and l0 > max_l0:
            continue
        if ub is not None and ub <= cur:
            if ub == cur and ua <= cur:
                cur_covered = True
            continue
        if ua > cur:
            lb = "(" if cur_covered else "["
            raise RuntimeError(f"gap in strong-coupling coverage: {lb}{cur}, {ua})")
        cur_covered = True
        if l0 > used_l0:
            used_l0 = l0
        if ub is None:
            reached_inf = True
            break
        if ub > cur:
            cur = ub
    require(reached_inf, f"strong-coupling coverage stops at {cur}, does not reach +inf")
    if max_l0 is not None:
        require(used_l0 <= max_l0, f"strong-coupling L0={used_l0} exceeds max {max_l0}")
    return used_l0


def main(argv=None):
    args = parse_args(sys.argv[1:] if argv is None else argv)
    try:
        exp_ncap = parse_pos_rat(args.expect_ncap)
        cli_weak = parse_pos_rat(args.expect_weak_u1) if args.expect_weak_u1 is not None else None
        cli_strong = parse_pos_rat(args.expect_strong_u0) if args.expect_strong_u0 is not None else None
        cli_max_l0 = parse_pos_int(args.expect_max_l0) if args.expect_max_l0 is not None else None
        cli_jobs = parse_pos_int(args.jobs)
    except ValueError:
        sys.stderr.write("ERROR: invalid numeric argument\n")
        sys.stdout.write("NOT VERIFIED\n")
        return 2
    if cli_max_l0 is not None and cli_max_l0 < 4:
        sys.stderr.write("ERROR: --expect-max-l0 must be >= 4\n")
        sys.stdout.write("NOT VERIFIED\n")
        return 2
    if cli_jobs > 256:
        sys.stderr.write("ERROR: --jobs must be in [1, 256]\n")
        sys.stdout.write("NOT VERIFIED\n")
        return 2

    suite_mode = (args.cert is None)
    if suite_mode and not DEFAULT_MANIFEST:
        sys.stderr.write("ERROR: no default manifest configured; pass --cert <file.hps1>\n")
        sys.stdout.write("NOT VERIFIED\n")
        return 2

    here = os.path.dirname(os.path.realpath(__file__))
    try:
        bd_abs = _select_build_dir(here, args.build_dir)
        if suite_mode:
            require(exp_ncap[0] * DEFAULT_NCAP[1] == DEFAULT_NCAP[0] * exp_ncap[1],
                    "suite mode requires default n_cap")
            if cli_weak is not None and DEFAULT_WEAK_U1 is not None:
                require(cli_weak[0] * DEFAULT_WEAK_U1[1] >= DEFAULT_WEAK_U1[0] * cli_weak[1],
                        "suite mode forbids weakening default weak U_1")
            if cli_strong is not None and DEFAULT_STRONG_U0 is not None:
                require(cli_strong[0] * DEFAULT_STRONG_U0[1] <= DEFAULT_STRONG_U0[0] * cli_strong[1],
                        "suite mode forbids weakening default strong U_0")
            jobs = []
            extra_checks = []
            for lbl, rel_xz, xz_sha, rel_parts, raw_sha, md, ml0 in DEFAULT_MANIFEST:
                slbl = sanitize_label(lbl)
                require(isinstance(rel_xz, str) and rel_xz.endswith(".hps1.xz")
                        and not os.path.isabs(rel_xz),
                        f"invalid manifest path for {slbl}")
                require(_is_sha256_hex(xz_sha) and _is_sha256_hex(raw_sha),
                        f"invalid manifest SHA-256 for {slbl}")
                rp_xz = os.path.normpath(os.path.join(here, rel_xz))
                require(_is_inside(here, rp_xz) and os.path.realpath(rp_xz) == rp_xz,
                        f"certificate must not be a symlink or escape release directory: {sanitize_label(rel_xz)}")
                if rel_parts:
                    require(2 <= len(rel_parts) <= MAX_PARTS,
                            f"invalid part count for {slbl}")
                    resolved = []
                    for idx, (rel_p, p_sha) in enumerate(rel_parts):
                        require(rel_p == f"{rel_xz}.part{idx:02d}",
                                f"invalid split part suffix for {slbl}")
                        require(_is_sha256_hex(p_sha),
                                f"invalid part SHA-256 for {slbl}")
                        rp = os.path.normpath(os.path.join(here, rel_p))
                        require(_is_inside(here, rp) and os.path.realpath(rp) == rp,
                                f"certificate must not be a symlink or escape release directory: {sanitize_label(rel_p)}")
                        resolved.append((rp, p_sha))
                    for idx in range(len(rel_parts), MAX_PARTS + 1):
                        require(not os.path.lexists(f"{rp_xz}.part{idx:02d}"),
                                f"unexpected extra split part for {slbl}")
                    has_unsplit = os.path.lexists(rp_xz)
                    has_any_part = any(os.path.lexists(rp) for rp, _ in resolved)
                    if has_unsplit and has_any_part:
                        # Verify both representations so a tampered or partial
                        # duplicate cannot hide behind a valid counterpart.
                        extra_checks.append((tuple(resolved), slbl, xz_sha))
                        chosen = ((rp_xz, xz_sha),)
                    elif has_unsplit:
                        chosen = ((rp_xz, xz_sha),)
                    elif has_any_part:
                        chosen = tuple(resolved)
                    else:
                        raise RuntimeError(f"certificate not found: {slbl}")
                else:
                    for idx in range(MAX_PARTS + 1):
                        require(not os.path.lexists(f"{rp_xz}.part{idx:02d}"),
                                f"unexpected extra split part for {slbl}")
                    chosen = ((rp_xz, xz_sha),)
                jobs.append((chosen, slbl, xz_sha, raw_sha, md, ml0))
        else:
            jobs = []
            extra_checks = []
            for cp in args.cert:
                in_cwd = os.path.lexists(cp) or (
                    cp.endswith(".xz") and os.path.lexists(cp + ".part00")
                )
                ap = cp if (os.path.isabs(cp) or in_cwd) else os.path.join(here, cp)
                use_split = ap.endswith(".xz.part00") or (
                    ap.endswith(".xz") and not os.path.lexists(ap)
                    and os.path.lexists(ap + ".part00")
                )
                if use_split:
                    base = ap[:-len(".part00")] if ap.endswith(".xz.part00") else ap
                    lbl = sanitize_label(os.path.basename(base))
                    plist = []
                    for idx in range(MAX_PARTS):
                        cand = f"{base}.part{idx:02d}"
                        if os.path.lexists(cand):
                            plist.append((cand, None))
                        else:
                            break
                    require(len(plist) >= 1, f"certificate not found: {lbl}")
                    for idx in range(len(plist) + 1, MAX_PARTS):
                        require(not os.path.lexists(f"{base}.part{idx:02d}"),
                                f"gap in split parts for {lbl}")
                    require(not os.path.lexists(f"{base}.part{MAX_PARTS:02d}"),
                            f"too many split parts for {lbl}")
                    jobs.append((tuple(plist), lbl, None, None, None, cli_max_l0))
                else:
                    jobs.append((((ap, None),), sanitize_label(os.path.basename(cp)),
                                 None, None, None, cli_max_l0))

        # Fail fast on missing, oversized, or tampered certificates before compiling.
        for parts, label, comp_sha, _, _, _ in jobs:
            _check_parts(parts, label, forbid_symlink=suite_mode,
                         exp_comp_sha=comp_sha)
        for parts, label, comp_sha in extra_checks:
            _check_parts(parts, label, forbid_symlink=True,
                         exp_comp_sha=comp_sha)

        m1_list = []
        m2_list = []
        with tempfile.TemporaryDirectory(prefix="hps1_verify_", dir=bd_abs) as tmp:
            ver_bin = compile_verifier(here, tmp, args.cxx)
            for parts, label, comp_sha, raw_sha, md, ml0 in jobs:
                eff_l0 = ml0
                if cli_max_l0 is not None:
                    eff_l0 = cli_max_l0 if eff_l0 is None else min(eff_l0, cli_max_l0)
                rec = verify_one(here, tmp, ver_bin, parts, label, exp_ncap,
                                 exp_raw_sha=raw_sha, exp_mode=md, max_l0=eff_l0,
                                 n_jobs=cli_jobs, forbid_symlink=suite_mode,
                                 exp_comp_sha=comp_sha)
                if rec[0] == "m1":
                    m1_list.append((rec[1], rec[2], rec[3]))
                else:
                    m2_list.append((rec[1], rec[2]))

        req_weak = cli_weak if cli_weak is not None else (DEFAULT_WEAK_U1 if suite_mode else None)
        req_strong = cli_strong if cli_strong is not None else (DEFAULT_STRONG_U0 if suite_mode else None)
        summary_parts = []
        tw = None
        best_l0 = None
        if req_weak is not None:
            tw = Fraction(req_weak[0], req_weak[1])
            best_l0 = check_weak_cover(
                m2_list, m1_list, tw,
                DEFAULT_WEAK_MAX_L0 if suite_mode else None,
            )
            summary_parts.append(f"(0, {tw}] for L >= {best_l0}")
        if req_strong is not None:
            t0 = Fraction(req_strong[0], req_strong[1])
            sl0 = check_strong_cover(m1_list, t0,
                                     DEFAULT_STRONG_MAX_L0 if suite_mode else None)
            summary_parts.append(f"[{t0}, +inf) for L >= {sl0}")
            if tw is not None and best_l0 is not None and tw >= t0:
                summary_parts.append(f"(0, +inf) for L >= {max(best_l0, sl0)}")
        if summary_parts:
            sys.stdout.write("COVERED: " + "; ".join(summary_parts) + "\n")
        sys.stdout.write("VERIFIED\n")
        return 0
    except Exception as exc:
        msg = str(exc) or type(exc).__name__
        sys.stderr.write("ERROR: " + sanitize(msg).replace("\n", "\nERROR: ") + "\n")
        sys.stdout.write("NOT VERIFIED\n")
        return 1


if __name__ == "__main__":
    sys.exit(main())
