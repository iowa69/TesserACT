#!/usr/bin/env python3
"""Every object of the engine that lives outside of any run (static, thread_local, at the level of a file) and can change is listed here, with the
reason why a run that goes on from a save point (src/save_point.h) need not find it in the file, or where it is in the file. An object that is not
in the list fails the test: whoever adds one has to say what becomes of it at a save point.

  check_statics.py [BUILD FOLDER]        needs objdump and c++filt, so it runs on Linux; elsewhere it says so and passes
"""
import glob, os, re, shutil, subprocess, sys

ROOM = 'working room of a thread: emptied or filled anew before each use, as for every number of threads'
FIXED = 'a table that is worked out at its first use and is always the same'
SPACE = 'where this run keeps the reads for its last steps: only time and memory depend on it, and a run that goes on finds its own place'
LEDGER = 'no save point is written or read with the decision ledger on'
KNOWN = {
    'base_certainty': {'callRoom': 'only tests set it', 'longFrom': 'only tests set it', 'judges': 'numbers the judges of one process: only different from one another',
                       'heldTrust': 'made and emptied behind the last point (the last steps)',
                       'allNCounts::n': 'set in the last steps, behind the last point, and read by the reports behind that',
                       'worthsOf::*': ROOM, 'Judge::operator()::last': ROOM + ' (it names its judge)'},
    'certain_ends': {'kBytes': FIXED, 'Mates::hear::hit': ROOM},
    'circle_lr': {'grid::g': FIXED},
    'copy_bases': {'placementRoom': 'only tests set it', 'Library::find::*': ROOM, 'Placements::add::*': ROOM, 'run::*': ROOM},
    'dev_fork_batch': {'interrupted': 'no save point is written or read under TESSERACT_DEV_FORK_BATCH'},
    'dm_audit': {'*': LEDGER},
    'end_solver': {'Engine::layAt::*': ROOM},
    'end_state': {'Mapper::map::*': ROOM},
    'envflags': {'marked': 'which switches were asked: in the head of the file'},
    'error_pieces': {'mixed::shares': FIXED},
    'evaluate': {'emptyStrings::kEmpty': FIXED, 'kCodes': FIXED, 'evaluateAssembly::keep': ROOM},
    'gapfill': {'nothing': 'empty for ever'},
    'gene_veto': {'kLetters': FIXED},
    'ledger': {'*': LEDGER},
    'letter_rates': {'of::cell': ROOM, 'own::cell': ROOM},
    'mate_join': {'judge::s': ROOM, 'learn::*': ROOM},
    'mate_words': {'find::operator()::p': ROOM},
    'om2_clonal': {'ClonalEngine::relativeName::none': 'empty for ever'},
    'om2_output': {'validateAgp::kTypes': FIXED},
    'organism_detect': {'lastDetection::r': 'made by main() before every run, one that goes on too'},
    'p2_emit': {'phixSet::kSet': FIXED, 'dropGroup::kPlasmid': FIXED, 'reportJsonMembers::*': FIXED},
    'p2_phix': {'phix174::kPhix': FIXED},
    'read_thread_evidence': {'words': ROOM, 'where': ROOM},
    'reads_place': {'keeper': 'made by every run at its beginning, for --meta: the output folder, the room, and what was said', 'most': 'only tests set it'},
    'texts_away': {'lettersFrom': 'only tests set it', 't': FIXED},
    'laid_words': {'lists': 'a number for every file, so that no thread takes the block of an earlier one', 'w': ROOM + ' (it names its file)'},
    'repeat_joint': {'placeRead::*': ROOM, 'rl::pairings::*': ROOM},
    'report_graph': {'g_drawerPgid': 'the program that draws, while it runs', 'g_timeoutSeconds': 'only tests set it'},
    'route_solver': {'route::Solver::score::*': ROOM, 'route::work::w': ROOM},
    'rule_count': {'counts': 'in the file: section program'},
    'save_point': {'literal::*': 'texts that are never taken away'},
    'second_layer': {'barNow': 'set behind the last point (the late steps)'},
    'second_layer_apply': {'voter::s': 'only tests set it'},
    'second_layer_trial': {'places::nothing': 'empty for ever', 'weigh::nothing': 'empty for ever'},
    'second_layer_witness': {'kTell': FIXED, 'Witnesses::Impl::shifted::*': FIXED},
    'selfcal': {'g_dumpRound': 'a number in the rows of TESSERACT_SELFCAL_DUMP, set anew by every round', 'seedModel::m': FIXED, 'report::r': 'in the file: section report'},
    'seqio': {'kLut': FIXED},
    'thin_places': {'kept::words': 'made and emptied behind the last point (the last steps)'},
    'util': {'left': 'in the file: section program', 'linesSaid': 'in the file: section program', 'firstPeak': 'in the file: section program', 'pastPeak': 'in the file: section program',
             'allowedMemory': 'set by every run from its own --max-memory', 'strictRoom': 'set by every run at its beginning',
             'savedIn': 'set in the last steps, behind the last point'},
}

def short(name):
    """The name without what stands in brackets, and without the common prefixes."""
    name = name.replace('(anonymous namespace)::', '').replace('operator()', 'operator@').replace('[abi:cxx11]', '')
    while True:
        cut = re.sub(r'<[^<>]*>|\([^()]*\)|\{[^{}]*\}', '', name.replace('->', ''))
        if cut == name: break
        name = cut
    name = re.sub(r'(#\d+|::|const| |&|\*)*::(?=[A-Za-z_]\w*$)', '::', name) if re.search(r'#|const', name) else name
    name = re.sub(r'^.* (?=\S+$)', '', name).replace('operator@', 'operator()')
    return re.sub(r'::+', '::', re.sub(r'^(ts::)(\w+::(?=\w+::|\w+$))?', '', name))

def main():
    build = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'build')
    if sys.platform != 'linux' or not shutil.which('objdump'): print('check_statics: left out, it needs objdump'); return 0
    bad = 0; seen = {}
    units = {os.path.basename(p)[:-4] for d in ('', 'isolate', 'meta') for p in glob.glob(os.path.join(build, '..', 'src', d, '*.cpp'))}
    for o in sorted(glob.glob(os.path.join(build, '*.o')) + glob.glob(os.path.join(build, '*', '*.o'))):
        unit = os.path.basename(o)[:-2]
        if unit not in units: continue
        for line in subprocess.run(['objdump', '-tC', o], capture_output=True, text=True, check=True).stdout.split('\n'):
            m = re.match(r'[0-9a-f]+ .{7} (\.(?:bss|data|tbss|tdata)\S*)\s+([0-9a-f]+)\s+(?:\.hidden )?(.*)', line)
            if not m or m[1].startswith('.data.rel.ro') or int(m[2], 16) == 0 or m[3].startswith(('guard variable', 'DW.ref', '.')): continue
            name = short(m[3]); known = KNOWN.get(unit, {})
            fits = [k for k in known if k == name or k == '*' or (k.endswith('::*') and name.startswith(k[:-3])) or name.endswith('::' + k)]
            if fits: seen.setdefault(unit, set()).update(fits)
            else: bad += 1; print(f'  not in the list: {unit}.cpp: {name}   ({m[3][:200]})')
    gone = [f'{u}.cpp: {k}' for u in KNOWN for k in KNOWN[u] if k not in seen.get(u, ())]
    for g in gone: print('  in the list, but no longer there:', g)
    print(f'check_statics: {sum(len(v) for v in seen.values())} known, {bad} unknown, {len(gone)} gone'); return bad > 0 or bool(gone)
if __name__ == '__main__': sys.exit(main())
