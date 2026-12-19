#!/usr/bin/env python3
"""Fault-injection self-test of the audit checks (every check has a case since R7-32).

WHY THIS EXISTS
    "A check without a fixture proving it fires is not a check"
    (VALIDATION_GUIDE Part 3): twice in the source project a static audit's
    silence was read as evidence about something it never looked at. Every
    check added in M0 therefore ships with a fault it must catch. This script
    copies the tree to a scratch folder, injects ONE fault per case, runs the
    relevant check function of audit_tree.py in that folder and asserts that
    (a) the healthy copy is silent and (b) the injected copy fires with the
    expected finding kind. It never touches the real tree.

USAGE
    python3 tools/audit_selftest.py        # from the toolbox root
    echo $?                                        # 0 = every fault caught

Created 2026-09-01 (CEST, UTC+02:00) with assistance from Claude (Anthropic),
model Claude Fable 5.1 -- R5 Level M0, WP-78.
Updated 2026-10-17 (CEST, UTC+02:00), WP-146: the build mode of build_manual.py
(BUILD_CASES, pandoc faked, one fault per case). With assistance from Claude
(Anthropic), model Claude Opus 5.5.
Updated 2026-12-09 (CET, UTC+01:00), WP-199: one scratch copy per run, restored
after each case, and a check's healthy run made once per check and reused by its
cases (CI_GUIDE D-27, finding F3). With assistance
from Claude (Anthropic), model Claude Opus 5.5.
"""
import importlib.util
import os
import re
import shutil
import sys
import tempfile

ROOT = os.getcwd()
if not os.path.isdir('+lsqvce'):
    sys.exit('run from the toolbox root (the folder holding +lsqvce)')

spec = importlib.util.spec_from_file_location(
    'audit_tree', os.path.join(ROOT, 'tools', 'audit_tree.py'))
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)

# R7-32: the scratch tree carries everything a check reads (the whole html
# set, the doc sources and builders, README / DEVELOPMENT, template), so
# every check -- not only the ten that had a case -- can be fault-injected.
COPY = ['+lsqvce', 'html', 'tools', 'tests',
        'runTest_lsqvce.m',     # WP-202: the gate, with the deep list, is in the root
        'examples', 'README.md', 'CHANGELOG.md', 'HANDOVER.md',
        'docs',                 # DEVELOPMENT, SETUP_GUIDE, GRAVFIRE_INTERFACE, sources, PDFs
        '.github']              # SETUP_GUIDE points at the workflow


def scratch():
    d = tempfile.mkdtemp(prefix='lsqvce_selftest_')
    for item in COPY:
        src = os.path.join(ROOT, item)
        dst = os.path.join(d, item)
        if os.path.isdir(src):
            shutil.copytree(src, dst, dirs_exist_ok=True)
        else:
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            shutil.copy(src, dst)
    return d


def snapshot(d):
    """{relative path: (size, mtime_ns)} of every file in the scratch tree D."""
    snap = {}
    for root, _dirs, files in os.walk(d):
        for fn in files:
            p = os.path.join(root, fn)
            st = os.stat(p)
            snap[os.path.relpath(p, d)] = (st.st_size, st.st_mtime_ns)
    return snap


def restore(d, snap):
    """Put the scratch tree D back to SNAP: a file a case changed or deleted is
    copied again from the real tree with the time SNAP holds, a file it added
    is removed, and so is a folder it added that is left empty. WP-199 (finding
    F3): one copy of the tree per run instead of one per case."""
    seen = set()
    for root, dirs, files in os.walk(d, topdown=False):
        for fn in files:
            p = os.path.join(root, fn)
            rel = os.path.relpath(p, d)
            seen.add(rel)
            if rel not in snap:
                os.remove(p)
                continue
            st = os.stat(p)
            if (st.st_size, st.st_mtime_ns) != snap[rel]:
                shutil.copy2(os.path.join(ROOT, rel), p)
                os.utime(p, ns=(snap[rel][1], snap[rel][1]))   # the time the snapshot holds
        for dn in dirs:
            q = os.path.join(root, dn)
            if not os.listdir(q) and not any(r.startswith(os.path.relpath(q, d) + os.sep) for r in snap):
                os.rmdir(q)
    for rel in set(snap) - seen:
        os.makedirs(os.path.dirname(os.path.join(d, rel)), exist_ok=True)
        shutil.copy2(os.path.join(ROOT, rel), os.path.join(d, rel))
        os.utime(os.path.join(d, rel), ns=(snap[rel][1], snap[rel][1]))


def run(check):
    audit.FINDINGS.clear()
    import io
    import contextlib
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        check()
    return list(audit.FINDINGS)


def append(path, text):
    with open(path, 'a', encoding='utf-8') as fh:
        fh.write(text)


CASES = []


def case(name, check, kind, mutate, expect_fire=True):
    CASES.append((name, check, kind, mutate, expect_fire))


# ---- 16: seven categories -------------------------------------------------
case('16 metamorphic is legal vocabulary', audit.check_test_categories, 'cat',
     lambda d: append(os.path.join(d, 'tests/test_zzz_selftest.m'),
                      'function tests = test_zzz_selftest\n'
                      '    tests = functiontests(localfunctions);\nend\n'
                      'function testMeta(tc)\n% categories: metamorphic | tags: concurrency\n'
                      '    lsqvce.fit;\nend\n'),
     expect_fire=False)
case('16 unknown category fires', audit.check_test_categories, 'cat',
     lambda d: append(os.path.join(d, 'tests/test_zzz_selftest.m'),
                      'function tests = test_zzz_selftest\n'
                      '    tests = functiontests(localfunctions);\nend\n'
                      'function testBogus(tc)\n% categories: bogus\n'
                      '    lsqvce.fit;\nend\n'))

# ---- 19: catch ratchet ----------------------------------------------------
case('19 new bare catch fires', audit.check_catch_ratchet, 'catch',
     lambda d: append(os.path.join(d, '+lsqvce/+util/getfielddef.m'),
                      '\nfunction zzzSelftest()\n    try\n        x = 1;\n'
                      '    catch\n        x = 2;\n    end\nend\n'))
case('19 stale baseline row fires', audit.check_catch_ratchet, 'catch',
     lambda d: append(os.path.join(d, 'tools/catch_baseline.csv'),
                      'engine.zzzNoSuchUnit:1,bare\n'))

# ---- 20: identifier catalogue --------------------------------------------
case('20 uncatalogued id fires', audit.check_id_catalogue, 'id-catalogue',
     lambda d: append(os.path.join(d, '+lsqvce/+util/getfielddef.m'),
                      "\nfunction zzzSelftest()\n"
                      "    error('lsqvce:selftest:injected', 'x');\nend\n"))
case('20 stale catalogue row fires', audit.check_id_catalogue, 'id-catalogue',
     lambda d: append(os.path.join(d, 'tools/error_ids.csv'),
                      'lsqvce:selftest:ghost,util.getfielddef,error,v4.0\n'))

# ---- 21: layering ratchet -------------------------------------------------
case('21 new upward call fires', audit.check_layering_ratchet, 'layering',
     lambda d: append(os.path.join(d, '+lsqvce/+kernel/dctI.m'),
                      '\nfunction zzzSelftest()\n    lsqvce.fit(struct());\nend\n'))
case('21 stale baseline row fires', audit.check_layering_ratchet, 'layering',
     lambda d: append(os.path.join(d, 'tools/layering_baseline.csv'),
                      'kernel.dctI,report,KERNEL,USER\n'))

# ---- 27 (R6 WP-101): a documented option with no consumer ----------------
# MinPasses and LogFile shipped dead for a whole review; this is the ratchet.
# The scratch copy carries +lsqvce, so the fault appends a property to the
# REAL Options.m copy and the check must see it as unread.
def add_dead_prop(d):
    p = os.path.join(d, '+lsqvce/Options.m')
    s = open(p, encoding='utf-8').read()
    s = s.replace("        OnPass     = []",
                  "        OnPass     = []\n        ZzzSelftest (1,1) double = 1", 1)
    open(p, 'w', encoding='utf-8').write(s)


def add_used_prop(d):
    p = os.path.join(d, '+lsqvce/Options.m')
    s = open(p, encoding='utf-8').read()
    s = s.replace("        OnPass     = []",
                  "        OnPass     = []\n        ZzzSelftest (1,1) double = 1", 1)
    open(p, 'w', encoding='utf-8').write(s)
    q = os.path.join(d, '+lsqvce/fit.m')
    append(q, "\n% selftest: opts.ZzzSelftest is read here\n")


case('27 a dead Options property fires', audit.check_options_are_consumed, 'options',
     add_dead_prop)

# ---- 28 (R6 WP-106): superseded claims ------------------------------------
def add_help_claim(d):
    # INSIDE the help block (before See also), where the check reads claims
    p = os.path.join(d, '+lsqvce/fit.m')
    lines = open(p, encoding='utf-8').read().split('\n')
    lines.insert(2, '%   Robust: Not combinable with `Estimate="noise"` in one run')
    open(p, 'w', encoding='utf-8').write('\n'.join(lines))


case('28 a retired claim in a help block fires', audit.check_superseded_claims, 'superseded',
     add_help_claim)
case('28 the same phrase after See also (a stamp) is silent', audit.check_superseded_claims,
     'superseded',
     lambda d: append(os.path.join(d, '+lsqvce/fit.m'),
                      '\n%   See also NOTHING\n%   Updated: Not combinable with `Estimate="noise"` was retired\n'),
     expect_fire=False)
def add_manual_claim(d):
    os.makedirs(os.path.join(d, 'docs/src/manual'), exist_ok=True)
    append(os.path.join(d, 'docs/src/manual/03_data.md'),
           "\n```matlab\nD.arcIdx = {1:m};\n```\n")


case('28 a retired usage form in the Manual fires', audit.check_superseded_claims, 'superseded',
     add_manual_claim)
case('27 a property something reads is silent', audit.check_options_are_consumed, 'options',
     add_used_prop, expect_fire=False)

# ---- 26 (R6 WP-99): markdown pointers ------------------------------------
# The scratch copy carries no scope document at all, so the healthy run checks
# zero pointers and is silent by construction; each fault WRITES the document
# it needs. The two silent cases are not decoration: both forms cost a
# refinement when the check was measured against the real tree, where a
# backticked COMMAND ("python3 tools/audit_tree.py") and a path written
# relative to its own document (docs/SETUP_GUIDE.md saying `tests/run_all_lsqvce.m`)
# were the only false positives it produced.
case('26 dead markdown link fires', audit.check_md_pointers, 'md-pointer',
     lambda d: append(os.path.join(d, 'README.md'),
                      '\nSee [the page](html/zzzNoSuchPage.html) for more.\n'))
case('26 dead backticked path fires', audit.check_md_pointers, 'md-pointer',
     lambda d: append(os.path.join(d, 'README.md'),
                      '\nRun `tools/zzzNoSuchScript.py` first.\n'))
case('26 a command with a live path is silent', audit.check_md_pointers, 'md-pointer',
     lambda d: append(os.path.join(d, 'README.md'),
                      '\nRun `matlab -batch runTest_lsqvce.m` to gate.\n'),
     expect_fire=False)
case('26 a path relative to its document is silent', audit.check_md_pointers, 'md-pointer',
     lambda d: append(os.path.join(d, 'docs/DEVELOPMENT.md'),
                      '\nThe runner is `tests/run_all_lsqvce.m`.\n'),
     expect_fire=False)



# ---- E-12 (R6 WP-93): the audit reads Windows paths like POSIX ones -------
# glob returns backslash-separated paths on Windows; every unit name, tier and
# index key is derived by '/'-string work. Simulate Windows on any platform by
# wrapping glob to hand back backslashes: the healthy tree must stay SILENT on
# checks 16 and 21 (before pglob: ~590 false category gaps and every layering
# baseline row reported stale).
def on_windows_paths(check):
    def wrapped():
        real = audit.glob.glob
        audit.glob.glob = lambda pat, **kw: [p.replace('/', '\\') for p in real(pat, **kw)]
        try:
            check()
        finally:
            audit.glob.glob = real
    wrapped.__name__ = check.__name__ + '_on_windows_paths'
    return wrapped


case('16 silent on Windows-style paths (E-12)', on_windows_paths(audit.check_test_categories),
     'cat', lambda d: None, expect_fire=False)
case('21 silent on Windows-style paths (E-12)', on_windows_paths(audit.check_layering_ratchet),
     'layering', lambda d: None, expect_fire=False)
case('21 new upward call still fires on Windows-style paths', on_windows_paths(audit.check_layering_ratchet),
     'layering',
     lambda d: append(os.path.join(d, '+lsqvce/+kernel/dctI.m'),
                      '\nfunction zzzSelftest()\n    lsqvce.fit(struct());\nend\n'))


# ---- 24 / 25 (R6 WP-94): help examples and the index ----------------------
case('24 example calling a deleted unit fires', audit.check_help_examples_call_live_units,
     'example',
     lambda d: append(os.path.join(d, '+lsqvce/+util/getfielddef.m'),
                      '\n%   EXAMPLE\n%     R = lsqvce.engine.zzzGone(1);\n'))
case('24 example calling a live unit is silent', audit.check_help_examples_call_live_units,
     'example',
     lambda d: append(os.path.join(d, '+lsqvce/+util/getfielddef.m'),
                      '\n%   EXAMPLE\n%     R = lsqvce.fit(data);\n'),
     expect_fire=False)
case('25 unit missing from index and helptoc fires', audit.check_index_lists_every_unit,
     'index',
     lambda d: append(os.path.join(d, '+lsqvce/+util/zzzNewUnit.m'),
                      'function zzzNewUnit()\n%ZZZNEWUNIT  x\nend\n'))
# ---- 29 (R6 WP-109): the PDF Manual's version surface --------------------
# The defect this check was written for is the REAL one: the tree went to
# 6.1.1 in WP-108 and lsqvce_manual.pdf stayed at 6.1.0 because nothing read
# it. The fault here reproduces exactly that -- move the ONE version source
# ahead and leave the PDF where it is. The other two cases are the
# fails-closed half: an unreadable PDF and a missing one must be findings,
# because a check that goes quiet when its instrument breaks is worse than no
# check at all.
def bump_version(d):
    p = os.path.join(d, '+lsqvce/Contents.m')
    s = open(p, encoding='utf-8').read()
    open(p, 'w', encoding='utf-8').write(
        re.sub(r'^%(\s*)Version(\s+)\S+', r'%\g<1>Version\g<2>9.9.9', s, count=1, flags=re.M))


case('29 a stale PDF title fires', audit.check_manual_pdf_version, 'manual-pdf',
     bump_version)
case('29 an unreadable PDF fires', audit.check_manual_pdf_version, 'manual-pdf',
     lambda d: open(os.path.join(d, 'docs', 'lsqvce_manual.pdf'), 'wb').write(b'%PDF-1.5\n%not a pdf\n'))
case('29 a missing PDF fires', audit.check_manual_pdf_version, 'manual-pdf',
     lambda d: os.remove(os.path.join(d, 'docs', 'lsqvce_manual.pdf')))

# ---- 2, 3, 7, 9, 10, 15 (R7-26): the checks see tests ----------------
# Since L8 these checks swept a top-level tests/ folder that no longer
# existed; a fault in a TEST file left the whole audit CLEAN. Each case
# injects into tests, where the check had been blind.
def edit(path, old, new):
    s = open(path, encoding='utf-8').read()
    assert old in s, 'selftest anchor not found in %s' % path
    open(path, 'w', encoding='utf-8').write(s.replace(old, new, 1))


TFILE = 'tests/test_util.m'
case('10 duplicate local function in a TEST file fires', audit.check_duplicate_functions,
     'duplicate', lambda d: append(os.path.join(d, TFILE),
                                   '\nfunction zzzDup()\nend\nfunction zzzDup()\nend\n'))
case('7 unbalanced end in a TEST file fires', audit.check_balance, 'balance',
     lambda d: append(os.path.join(d, TFILE), '\nfunction zzzOpen()\n    if true\nend\n'))
case("7 ['^' f(x) '$'] in a TEST file is silent", audit.check_balance, 'balance',
     lambda d: append(os.path.join(d, TFILE),
                      "\nfunction zzzCat()\n    p = ['^' upper('x') '$'];\nend\n"),
     expect_fire=False)
case('2 removed name in TEST code fires', audit.check_removed_names, 'names',
     lambda d: append(os.path.join(d, TFILE),
                      '\nfunction zzzOld()\n    covModelFactory(1);\nend\n'))
case('15 wrong H1 in a TEST file fires', audit.check_h1_names, 'h1',
     lambda d: edit(os.path.join(d, TFILE), '%TEST_UTIL ', '%TEST_ZZZ '))
case('3 nc as leading arg in TEST code fires', audit.check_signatures, 'signature',
     lambda d: append(os.path.join(d, TFILE),
                      '\nfunction zzzSig()\n    adjustBlock(nc, {}, 1);\nend\n'))
case('3 a missing adjustBlock fires', audit.check_signatures, 'signature',
     lambda d: os.remove(os.path.join(d, '+lsqvce/+engine/adjustBlock.m')))
case('9 a diverging block-spec literal fires', audit.check_spec_fields, 'spec',
     lambda d: edit(os.path.join(d, '+lsqvce/+engine/fitDeclaration.m'),   # WP-162: fit's body
                    "'dayList', dl, 'name', nm);", "'dayList', dl, 'name', nm, 'zzz', 1);"))
case('9 no block-spec literal at all fires', audit.check_spec_fields, 'spec',
     lambda d: [os.remove(os.path.join(d, p)) for p in
                ('+lsqvce/+engine/fitDeclaration.m', '+lsqvce/+engine/private/normalizeSystems.m')])


# ---- 16 (R7-27): the matrix credits code in gated suites only ------------
def credit_by_comment_only(d):
    # strip every code reference to lsqvce.engine.resolveNc from the suites,
    # leaving a comment that names it: the contract cell must open
    for f in audit.pglob(os.path.join(d, 'tests/test_*.m')):
        s = open(f, encoding='utf-8').read()
        if 'lsqvce.engine.resolveNc(' in s:
            s = s.replace('lsqvce.engine.resolveNc(', 'zzzGone(')
            open(f, 'w', encoding='utf-8').write(s)
    append(os.path.join(d, 'tests/test_zzz_selftest.m'),
           'function tests = test_zzz_selftest\n'
           '    tests = functiontests(localfunctions);\nend\n'
           'function testOnlyAComment(tc)\n% categories: contract\n'
           '    % lsqvce.engine.resolveNc is named here, never called\n'
           '    tc.verifyTrue(true);\nend\n')


def credit_from_excluded_suite(d):
    for f in audit.pglob(os.path.join(d, 'tests/test_*.m')):
        s = open(f, encoding='utf-8').read()
        if 'lsqvce.engine.resolveNc(' in s:
            open(f, 'w', encoding='utf-8').write(
                s.replace('lsqvce.engine.resolveNc(', 'zzzGone('))
    append(os.path.join(d, 'tests/test_speed.m'),
           '\nfunction testZzzSpeedOnly(tc)\n% categories: contract\n'
           '    lsqvce.engine.resolveNc({struct(\'nc\', 1)});\nend\n')


case('16 a unit credited only by a comment fires', audit.check_test_categories, 'cat',
     credit_by_comment_only)
case('16 a unit credited only by the excluded benchmark fires', audit.check_test_categories,
     'cat', credit_from_excluded_suite)
case('16 a stale exemption row fires', audit.check_test_categories, 'cat',
     lambda d: append(os.path.join(d, 'tests/category_exemptions.csv'),
                      'kernel.robustWeights,contract,zzz selftest\n'))
case('16 a contract exemption for a validating unit fires', audit.check_test_categories,
     'cat', lambda d: append(os.path.join(d, 'tests/category_exemptions.csv'),
                             'engine.runMeta,contract,zzz selftest\n'))
case('16 a duplicated exemption row fires', audit.check_test_categories, 'cat',
     lambda d: append(os.path.join(d, 'tests/category_exemptions.csv'),
                      'engine.QRSystem,speed,zzz twice\n'))

# ---- R7-32: a fault case for every check that had none --------------------
PKGF = '+lsqvce/+util/getfielddef.m'
ZZZ_SUITE = ('function tests = test_zzz_selftest\n'
             '    tests = functiontests(localfunctions);\nend\n'
             'function testZzz(tc)\n% categories: contract\n'
             '    tc.verifyTrue(true);\nend\n')
case('1 an unregistered suite fires', audit.check_test_registration, 'tests',
     lambda d: append(os.path.join(d, 'tests/test_zzz_selftest.m'), ZZZ_SUITE))
case('4 a unit without its html page fires', audit.check_doc_coverage, 'docs',
     lambda d: os.remove(os.path.join(d, 'html/lsqvce.fit.html')))
case('5 a dead html link fires', audit.check_links, 'links',
     lambda d: append(os.path.join(d, 'html/index.html'), '<a href="zzz_nowhere.html">x</a>\n'))
case('6 a .js file fires', audit.check_no_js, 'js',
     lambda d: append(os.path.join(d, 'html/zzz.js'), 'var x = 1;\n'))
case('8 a hardcoded banner fires', audit.check_banners, 'banner',
     lambda d: append(os.path.join(d, PKGF),
                      "\nfunction zzzBanner()\n    lsqvce.util.log.msg('[zzz] hi\\n');\nend\n"))
case('10b a second makeKeyFcn fires', audit.check_dedup_lock, 'dedup-lock',
     lambda d: append(os.path.join(d, TFILE), '\nfunction k = makeKeyFcn(x)\n    k = x;\nend\n'))
case('11 retired stage vocabulary in output fires', audit.check_deprecated_words, 'words',
     lambda d: append(os.path.join(d, PKGF),
                      "\nfunction zzzWords()\n    lsqvce.util.log.msg('OUTER PASS 1\\n');\nend\n"))
case('12 an addpath to a missing folder fires', audit.check_addpath_targets, 'addpath',
     lambda d: append(os.path.join(d, TFILE),
                      "\nfunction zzzPath(root)\n    addpath(fullfile(root, 'zzz_nope'));\nend\n"))
case('13 a removed name in an html example fires', audit.check_html_examples, 'html-example',
     lambda d: append(os.path.join(d, 'html/index.html'), '<pre>runtests(\'x\')</pre>\n'))
case('14 a cited id nothing raises fires', audit.check_error_ids, 'error-id',
     lambda d: append(os.path.join(d, PKGF), '\n% lsqvce:zz:ghost is cited here\n'))
case('14 an id raised only by a TEST does not count', audit.check_error_ids, 'error-id',
     lambda d: (append(os.path.join(d, PKGF), '\n% lsqvce:zz:ghost is cited here\n'),
                append(os.path.join(d, TFILE),
                       "\nfunction zzzGhost()\n    error('lsqvce:zz:ghost', 'x');\nend\n")))
case('17 a wrong test-point claim fires', audit.check_readme_sync, 'readme',
     lambda d: append(os.path.join(d, TFILE),
                      '\nfunction testZzzExtra(tc)\n% categories: contract\n'
                      '    tc.verifyTrue(true);\nend\n'))
case('17 a block-commented test is not counted', audit.check_readme_sync, 'readme',
     lambda d: append(os.path.join(d, TFILE),
                      '\n%{\nfunction testZzzHidden(tc)\n% categories: contract\n'
                      '    tc.verifyTrue(true);\nend\n%}\n'),
     expect_fire=False)
case('18 a tier row naming nothing fires', audit.check_tiers_and_case, 'tiers',
     lambda d: append(os.path.join(d, 'tools/tiers.csv'), 'zzzGhost,USER,selftest\n'))
case('22 a page that drifted from its help fires', audit.check_pages_match_help, 'docdrift',
     lambda d: append(os.path.join(d, 'html/lsqvce.fit.html'), '<p>zzz drift</p>\n'))
def manual_knobs_only():
    # check 23's rebuild half needs the CI runner's pandoc; this case tests
    # its OTHER half (every knob and group field described), so a box without
    # pandoc (the Windows baseline in CLAUDE.md) still runs the self-test clean
    audit.check_manual_built_and_complete()
    audit.FINDINGS[:] = [f for f in audit.FINDINGS if 'could not be rebuilt' not in f[1]]


case('23 a group field missing from the API reference fires', manual_knobs_only,
     'manual', lambda d: edit(os.path.join(d, 'docs/src/api/04_options.md'),
                              '`SkipThreshold`', 'SkipThreshold'))


# ---- 27 groups (R7-22) and 30 (R7-28): the new instruments ---------------
def add_dead_group_field(d):
    # since 10.0.0 the group defaults live in the schema of the target "Options"
    edit(os.path.join(d, '+lsqvce/private/optionsSchemas.m'),
         '    "SkipThreshold", 0.2, "double", [NaN NaN], see, {"AllowNaN", true}\n',
         '    "SkipThreshold", 0.2, "double", [NaN NaN], see, {"AllowNaN", true}\n'
         '    "ZzzDead", 1, "double", [NaN NaN], see, {"AllowNaN", true}\n')


case('27 a group field nothing reads fires', audit.check_options_are_consumed, 'options',
     add_dead_group_field)
def options_with_injected_debt():
    # the fault is a debt entry for a field the package READS (WP-116 emptied
    # the real list); the marker file in the scratch tree switches it on
    saved = set(audit.DEAD_GROUP_DEBT)
    if os.path.exists('zzz_debt_marker'):
        audit.DEAD_GROUP_DEBT.add(('NoiseEstimation', 'Grid'))
    try:
        audit.check_options_are_consumed()
    finally:
        audit.DEAD_GROUP_DEBT.clear()
        audit.DEAD_GROUP_DEBT.update(saved)


case('27 a debt entry for a field that is read fires', options_with_injected_debt, 'options',
     lambda d: append(os.path.join(d, 'zzz_debt_marker'), 'x'))


def add_uncatalogued_untested_id(d):
    append(os.path.join(d, PKGF),
           "\nfunction zzzNew()\n    error('lsqvce:getfielddef:zzzNew', 'x');\nend\n")
    append(os.path.join(d, 'tools/error_ids.csv'),
           'lsqvce:getfielddef:zzzNew,util.getfielddef,error,v6.1\n')


case('30 a new catalogued id no test fires fires', audit.check_ids_fired_by_tests, 'id-fired',
     add_uncatalogued_untested_id)
case('30 a baseline row for an id a test fires fires', audit.check_ids_fired_by_tests,
     'id-fired', lambda d: append(os.path.join(d, 'tools/unfired_ids_baseline.csv'),
                                  'lsqvce:fit:badPrior,fit\n'))

# ---- 28 (R7-25): wrapped help lines and runtime message bodies -----------
ZZZ_UNIT = '+lsqvce/+util/zzzSelftest.m'
case('28 a claim wrapped across two help lines fires', audit.check_superseded_claims,
     'superseded', lambda d: append(os.path.join(d, ZZZ_UNIT),
                                    'function zzzSelftest()\n%ZZZSELFTEST  x.\n'
                                    '%   fewer live rows than parameters + 1 (beyond the\n'
                                    '%   breakdown point; selftest)\nend\n'))
case('28 a claim inside a runtime message fires', audit.check_superseded_claims,
     'superseded', lambda d: append(os.path.join(d, ZZZ_UNIT),
                                    "function zzzSelftest()\n%ZZZSELFTEST  x.\n"
                                    "    error('lsqvce:zzz:x', ['left too few rows: beyond the ' ...\n"
                                    "          'breakdown point of any M-estimator']);\nend\n"))
case('28 the same words split by a real line break in prose are silent',
     audit.check_superseded_claims, 'superseded',
     lambda d: append(os.path.join(d, ZZZ_UNIT),
                      'function zzzSelftest()\n%ZZZSELFTEST  x.\n'
                      '%   beyond the scope here.\n%   The breakdown is elsewhere.\nend\n'),
     expect_fire=False)

# ---- 31 (R7-35): an accepted Name-Value option its help never names --------
ZZZ_NV = '+lsqvce/+engine/zzzSelftestNV.m'
case('31 an undocumented accepted option fires', audit.check_nv_options_documented, 'nvdoc',
     lambda d: append(os.path.join(d, ZZZ_NV),
                      "function zzzSelftestNV(opt)\n%ZZZSELFTESTNV  x.\n"
                      "%   'Alpha'  the documented one\n%\n%   See also LSQVCE.FIT\n"
                      "arguments\n    opt.Alpha (1,1) double = 1\n"
                      "    opt.Hidden (1,1) double = 2\nend\nend\n"))
case('31 a documented option is silent', audit.check_nv_options_documented, 'nvdoc',
     lambda d: append(os.path.join(d, ZZZ_NV),
                      "function zzzSelftestNV(opt)\n%ZZZSELFTESTNV  x.\n"
                      "%   'Alpha'  the documented one\n%\n%   See also LSQVCE.FIT\n"
                      "arguments\n    opt.Alpha (1,1) double = 1\nend\nend\n"),
     expect_fire=False)

# ---- 32 (R7-34): a reference to a unit that does not exist ----------------
case('32 a See-also entry naming a deleted unit fires', audit.check_unit_references_resolve,
     'unitref', lambda d: append(os.path.join(d, ZZZ_UNIT),
                                 'function zzzSelftest()\n%ZZZSELFTEST  x.\n%\n'
                                 '%   See also LSQVCE.ENGINE.ADJUSTVCE\nend\n'))
case('32 a runtime remedy naming a deleted unit fires', audit.check_unit_references_resolve,
     'unitref', lambda d: append(os.path.join(d, ZZZ_UNIT),
                                 "function zzzSelftest()\n%ZZZSELFTEST  x.\n"
                                 "    error('lsqvce:zzz:x', 'use lsqvce.engine.robust instead');\nend\n"))
case('32 a deleted unit inside a dated stamp is history, silent',
     audit.check_unit_references_resolve, 'unitref',
     lambda d: append(os.path.join(d, ZZZ_UNIT),
                      'function zzzSelftest()\n%ZZZSELFTEST  x.\n%\n%   See also LSQVCE.FIT\n%\n'
                      '%   Updated 2026-10-10, lsqvce.engine.adjust retired.\nend\n'),
     expect_fire=False)


# ---- 33 (R7-44): long functions / long lines are recorded ceilings ---------
def add_long_function(d):
    append(os.path.join(d, '+lsqvce/+util/zzzLong.m'),
           'function zzzLong()\n%ZZZLONG  x.\n' + '    x = 1;\n' * 420 + 'end\n')
def grow_recorded_function(d):
    # WP-86 part 4: the recorded functions live in verdict.m; three code lines in
    # front of snoop's header land in diagnose's measured region (465 recorded)
    p = os.path.join(d, '+lsqvce/+engine/verdict.m')
    s = open(p, encoding='utf-8').read()
    s = s.replace('\nfunction [sol, D, REJ] = snoop(', '\n    x = 1;\n' * 3 + 'function [sol, D, REJ] = snoop(', 1)
    open(p, 'w', encoding='utf-8').write(s)
case('33 an unrecorded long function fires', audit.check_length_ratchets, 'length', add_long_function)
case('33 a recorded long function that grows fires', audit.check_length_ratchets, 'length',
     grow_recorded_function)
case('33 a stale long-function row fires', audit.check_length_ratchets, 'length',
     lambda d: append(os.path.join(d, 'tools/long_functions.csv'),
                      '+lsqvce/fit.m,fit,999,"no longer long"\n'))
case('33 a new line over 120 characters fires', audit.check_length_ratchets, 'length',
     lambda d: append(os.path.join(d, ZZZ_UNIT),
                      'function zzzSelftest()\n%ZZZSELFTEST  x.\n    y = ' + '1 + ' * 40 + '1;\nend\n'))


# ---- 34 (WP-138): the ACCURACY ratchet ----------------------------------------
case('34 a new unit without an ACCURACY block fires', audit.check_accuracy_ratchet, 'accuracy',
     lambda d: append(os.path.join(d, ZZZ_UNIT),
                      'function zzzSelftest()\n%ZZZSELFTEST  x.\n%\n%   See also LSQVCE.FIT\nend\n'))
case('34 a new unit that states its ACCURACY is silent', audit.check_accuracy_ratchet, 'accuracy',
     lambda d: append(os.path.join(d, ZZZ_UNIT),
                      'function zzzSelftest()\n%ZZZSELFTEST  x.\n%\n%   ACCURACY\n'
                      '%     Not applicable: no arithmetic.\nend\n'),
     expect_fire=False)
case('34 a frozen row whose unit states its ACCURACY is stale and fires',
     audit.check_accuracy_ratchet, 'accuracy',
     lambda d: append(os.path.join(d, 'tools/accuracy_baseline.csv'), 'engine.verdict,v6.24.0\n'))
# WP-139: the baseline is empty -- a unit that loses its heading fires, whichever it
# is, and a prose line that merely starts with the word (a wrapped stamp) is no heading
case('34 a unit whose ACCURACY heading is gone fires; a prose line starting with the word is none',
     audit.check_accuracy_ratchet, 'accuracy',
     lambda d: edit(os.path.join(d, '+lsqvce/+util/onPass.m'), '%   ACCURACY\n',
                    '%   PRECISION\n%   ACCURACY block, ACCURACY; or ACCURACY, as prose\n'))


# ======================================================================
# BUILD MODE of build_manual.py (WP-146, finding B5 of HANDOVER 12.77):
# check 23 drives the builder in CHECK mode only, so nothing exercised what
# a build writes. These cases build both documents in a scratch copy with
# pandoc FAKED (it writes its -o file; no pandoc or xelatex needed), every
# committed output first set to a sentinel, and assert which of a
# document's four outputs -- html/lsqvce_<doc>.html, lsqvce_<doc>.pdf and
# the tracked docs/src/manual/_build/lsqvce_<doc>.md / .html -- were
# replaced, under one fault each.
# ======================================================================
import contextlib
import io
import subprocess
import types

OLD = 'OLD -- the committed state\n'


def deep_edit(old, new):
    def mutate(d):
        edit(os.path.join(d, 'runTest_lsqvce.m'), old, new)
    return mutate


case('35 a deep point that does not exist fires', audit.check_deep_list, 'deep',
     deep_edit("'test_helpExamples/testEveryHelpExampleRuns', 'D2'",
               "'test_helpExamples/testNoSuchPoint', 'D2'"))
case('35 an unknown kind fires', audit.check_deep_list, 'deep',
     deep_edit("'test_helpExamples/testEveryHelpExampleRuns', 'D2'",
               "'test_helpExamples/testEveryHelpExampleRuns', 'D9'"))
case('35 a D4 row without a representative fires', audit.check_deep_list, 'deep',
     deep_edit("'test_vcePolicy/testRobustLevelOfARedStreamMatchesThePlainRun', 'D4', { ...\n"
               "            'test_vcePolicy/testRobustLevelOfARedStreamOnFourSeeds'}",
               "'test_vcePolicy/testRobustLevelOfARedStreamMatchesThePlainRun', 'D4', {}"))
case('35 a representative that is itself deep fires', audit.check_deep_list, 'deep',
     deep_edit("'test_vcePolicy/testRobustLevelOfARedStreamOnFourSeeds'}",
               "'test_vcePolicy/testHuberKeepsTheCleanLevel'}"))
case('35 a representative that does not exist fires', audit.check_deep_list, 'deep',
     deep_edit("'test_vcePolicy/testRobustLevelOfARedStreamOnFourSeeds'}",
               "'test_vcePolicy/testGone'}"))
case('35 a D2 row without a representative is silent', audit.check_deep_list, 'deep',
     deep_edit("'test_helpExamples/testEveryHelpExampleRuns', 'D2', {}",
               "'test_helpExamples/testEveryHelpExampleRuns', 'D2', {}"), expect_fire=False)


def outputs(d, name):
    stem = 'lsqvce_' + name
    b = os.path.join(d, 'docs', 'src', 'manual', '_build')
    return [os.path.join(d, 'html', stem + '.html'), os.path.join(d, 'docs', stem + '.pdf'),
            os.path.join(b, stem + '.md'), os.path.join(b, stem + '.html')]


def seed(d):
    for name in ('manual', 'api'):
        for p in outputs(d, name):
            os.makedirs(os.path.dirname(p), exist_ok=True)
            with open(p, 'w', encoding='utf-8') as fh:
                fh.write(OLD)


def state(d, name):
    """'old' / 'new' per output of one document."""
    out = []
    for p in outputs(d, name):
        with open(p, encoding='utf-8', errors='replace') as fh:
            out.append('old' if fh.read() == OLD else 'new')
    return out


class FakePandoc:
    """subprocess.run stand-in: writes the -o file; fails the PDF call of the
    documents named in fail_pdf; records every call's keyword arguments."""

    def __init__(self, fail_pdf=()):
        self.fail_pdf = set(fail_pdf)
        self.calls = []

    def __call__(self, args, **kw):
        self.calls.append(kw)
        out = args[args.index('-o') + 1]
        doc = 'manual' if 'lsqvce_manual' in os.path.basename(out) else 'api'
        if out.endswith('.pdf') and doc in self.fail_pdf:
            return types.SimpleNamespace(returncode=43, stdout='',
                                         stderr='xelatex: the fault injected for %s\n' % doc)
        with open(out, 'w', encoding='utf-8') as fh:
            fh.write('NEW %s built by the fake pandoc\n' % os.path.basename(out))
            if out.endswith('.pdf'):                # a trailer as xdvipdfmx writes it, with an
                ident = os.urandom(16).hex()        # identifier that differs on every build (WP-207)
                fh.write('trailer << /ID [<%s><%s>] >>\n' % (ident, ident))
        return types.SimpleNamespace(returncode=0, stdout='', stderr='')


def load_builder(d):
    spec = importlib.util.spec_from_file_location(
        'bm_selftest', os.path.join(d, 'tools', 'build_manual.py'))
    bm = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bm)
    return bm


def run_build(d, fake, check=False, before=None):
    """main() of the scratch copy's builder under the fake; returns (result, error)."""
    os.chdir(d)
    real = subprocess.run
    subprocess.run = fake
    try:
        bm = load_builder(d)
        if before:
            before(bm)
        with contextlib.redirect_stdout(io.StringIO()):
            return bm.main(check=check), None
    except Exception as e:                         # the defect B2 is exactly this escaping
        return None, '%s: %s' % (type(e).__name__, e)
    finally:
        subprocess.run = real
        os.chdir(ROOT)


BUILD_CASES = []


def build_case(name):
    def reg(fn):
        BUILD_CASES.append((name, fn))
        return fn
    return reg


@build_case('B5 a healthy build replaces all four outputs of both documents')
def _(d):
    res, err = run_build(d, FakePandoc())
    want = (True, None, ['new'] * 4, ['new'] * 4)
    got = (res, err, state(d, 'manual'), state(d, 'api'))
    return got == want, got


@build_case('B3/B4 a failed PDF leaves all four outputs of that document, builds the other')
def _(d):
    res, err = run_build(d, FakePandoc(fail_pdf={'manual'}))
    want = (False, None, ['old'] * 4, ['new'] * 4)
    got = (res, err, state(d, 'manual'), state(d, 'api'))
    return got == want, got


@build_case('B2 an exception in one document is caught, the other still built')
def _(d):
    def broken(bm):
        def raise_(*a, **k):
            raise RuntimeError('the fault injected into the API appendix')
        bm.DOCS['api']['appendix'] = raise_
    res, err = run_build(d, FakePandoc(), before=broken)
    want = (False, None, ['new'] * 4, ['old'] * 4)
    got = (res, err, state(d, 'manual'), state(d, 'api'))
    return got == want, got


@build_case('B1 a target that cannot be replaced (a PDF open in a viewer) is caught per document')
def _(d):
    locked = os.path.join(d, 'docs', 'lsqvce_manual.pdf')
    real_replace, real_copy = os.replace, shutil.copyfile

    def guard(fn):
        def wrapped(src, dst, *a, **k):
            if os.path.abspath(dst) == os.path.abspath(locked):
                raise PermissionError(13, 'locked by a viewer (injected)', dst)
            return fn(src, dst, *a, **k)
        return wrapped
    os.replace, shutil.copyfile = guard(real_replace), guard(real_copy)
    try:
        res, err = run_build(d, FakePandoc())
    finally:
        os.replace, shutil.copyfile = real_replace, real_copy
    want = (False, None, ['old'] * 4, ['new'] * 4)
    got = (res, err, state(d, 'manual'), state(d, 'api'))
    return got == want, got


@build_case('B7 check mode reports the stale documents and writes nothing in the tree')
def _(d):
    res, err = run_build(d, FakePandoc(), check=True)
    want = (['manual', 'api'], None, ['old'] * 4, ['old'] * 4)
    got = (res, err, state(d, 'manual'), state(d, 'api'))
    return got == want, got


@build_case('B8 two builds of the same sources give the same PDF bytes (WP-207)')
def _(d):
    copies = []
    for _ in range(2):
        r, err = run_build(d, FakePandoc())
        with open(os.path.join(d, 'docs', 'lsqvce_manual.pdf'), 'rb') as fh:
            copies.append(fh.read())
    ok = r is True and err is None and copies[0] == copies[1] and b'/ID' in copies[0]
    return ok, (r, err, copies[0] == copies[1])


@build_case('B6 every captured pandoc call decodes its output as UTF-8, errors replaced')
def _(d):
    fake = FakePandoc()
    run_build(d, fake)
    captured = [kw for kw in fake.calls if kw.get('capture_output') or kw.get('text')]
    ok = bool(captured) and all(kw.get('encoding') == 'utf-8' and kw.get('errors') == 'replace'
                                for kw in captured)
    return ok, [{k: v for k, v in kw.items() if k in ('text', 'encoding', 'errors', 'capture_output')}
                for kw in fake.calls]


def build_main():
    failures = 0
    print('build-mode self-test of build_manual.py: %d cases' % len(BUILD_CASES))
    for name, fn in BUILD_CASES:
        d = scratch()
        try:
            seed(d)
            ok, detail = fn(d)
        finally:
            os.chdir(ROOT)
            shutil.rmtree(d, ignore_errors=True)
        print('  [%s] %s' % ('ok' if ok else 'FAIL', name))
        if not ok:
            print('         got: %s' % (detail,))
            failures += 1
    return failures

def main():
    failures = 0
    print('audit self-test: %d cases' % len(CASES))
    # WP-199 (CI_GUIDE D-27, finding F3): the healthy run of a check is the same
    # for every case of that check -- the same clean tree, a read-only check
    # (audit_tree keeps no cache between calls) -- so it runs once per check
    # object and is reused. A wrapped check (a lambda, on_windows_paths) is a
    # new object per case and still runs its own. On A8 the 82 cases took about
    # 2 min 10 s, two thirds of a docs pull request's static checks.
    healthy_of = {}
    d = scratch()
    snap = snapshot(d)
    try:
        for name, check, kind, mutate, expect_fire in CASES:
            try:
                os.chdir(d)
                key = (id(check), kind)
                if key not in healthy_of:
                    healthy_of[key] = [f for f in run(check) if f[0] == kind]
                healthy = healthy_of[key]
                mutate(d)
                fired = [f for f in run(check) if f[0] == kind]
            finally:
                os.chdir(ROOT)
                restore(d, snap)
            if snapshot(d) != snap:
                # a case's fault left in the tree would make the next case fire
                # for the wrong reason, so a failed restore is a failure
                failures += 1
                print('  [FAIL] %s: the scratch tree was not restored' % name)
            ok_healthy = not healthy
            ok_fault = bool(fired) == expect_fire
            status = 'ok' if (ok_healthy and ok_fault) else 'FAIL'
            if status == 'FAIL':
                failures += 1
            print('  [%s] %-40s healthy:%d  after fault:%d  (expected fire=%s)'
                  % (status, name, len(healthy), len(fired), expect_fire))
    finally:
        shutil.rmtree(d, ignore_errors=True)
    failures += build_main()                       # WP-146 (B5): the builder's build mode
    if failures:
        print('%d self-test case(s) FAILED' % failures)
        return 1
    print('every fault caught, healthy copies silent')
    return 0


if __name__ == '__main__':
    sys.exit(main())
