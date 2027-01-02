#!/usr/bin/env python3
"""Per-device Genius files (workbench/device_deck.py): parsing, lookup, and the four shipped example flows."""
import os
from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
os.environ['XDG_CONFIG_HOME'] = tempfile.mkdtemp()   # before tcad_paths is imported
sys.path[:0] = [str(ROOT / 'workbench'), str(ROOT / 'suprem4/tools')]
import device_deck  # noqa: E402
from electrical import MEASUREMENTS  # noqa: E402
from implant_study import deck_project, device_spec, validate_project  # noqa: E402
import maskdeck  # noqa: E402

GOOD = """# comment
# @env GENIUS_X=1
physics mobility=ialm qf=2e10 vandort=on contact_res=40
CONTACT Type=GateContact ID=gate WorkFunction=5.29
CONTACT Type=OhmicContact ID=drain Material=tisi2
CONTACT Type=OhmicContact ID=body Label=backside
CONTACT Type=OhmicContact ID=source Label=src
MODEL Region=Silicon II=Local
METHOD Type=DDML1 NS=Basic LS=MUMPS MaxIteration=60
test transfer vds=-0.05 vds.high=-3.3 vgs.stop=-3.3 criterion=1e-7 vbs=0,1 body=body
test output vgs=-1,-2 vds.stop=-3
test custom prefix=mine
SOLVE Type=DCSWEEP VScan=drain VStart=0 VStep=-0.5 VStop=-1 out.prefix=mine
"""


def expect_error(text, fragment):
    try:
        device_deck.parse(text)
    except ValueError as error:
        assert fragment in str(error), (fragment, str(error))
        return
    raise AssertionError(f'expected an error with {fragment!r}')


def parsing():
    deck = device_deck.parse(GOOD)
    assert deck.models.mobility == 'IALM' and deck.models.qf == 2e10 and deck.models.vandort
    assert deck.models.contact_res == 40
    names = {item['name']: item for item in deck.contacts}
    assert names['gate'] == {'name': 'gate', 'kind': 'gate', 'work_function': 5.29, 'target': 'region',
                             'label': 'gate', 'material': None}
    assert names['drain']['material'] == 10 and names['body']['target'] == 'backside'
    assert names['source']['label'] == 'src'
    assert deck.options == ['# @env GENIUS_X=1', 'MODEL Region=Silicon II=Local']
    assert deck.method_card.startswith('METHOD') and deck.global_card is None
    kinds = [(test['kind'], test['values']['prefix']) for test in deck.tests]
    assert kinds == [(MEASUREMENTS[1], 'transfer'), (MEASUREMENTS[0], 'output'), ('custom', 'mine')], kinds
    transfer = deck.tests[0]['values']
    assert transfer['drain_bias'] == '-0.05' and transfer['stop'] == '-3.3' and transfer['body_biases'] == '0,1'
    assert transfer['start'] == '0' and transfer['ramp_step'] == '0.1'
    assert deck.tests[2]['cards'] == ['SOLVE Type=DCSWEEP VScan=drain VStart=0 VStep=-0.5 VStop=-1 out.prefix=mine']
    expect_error('physics speed=1', 'physics has no speed=')
    expect_error('CONTACT Type=GateContact ID=g', 'WorkFunction')
    expect_error('CONTACT Type=OhmicContact ID=s Res=10', 'contact_res')
    expect_error('CONTACT Type=OhmicContact ID=s\nSOLVE Type=Equilibrium', 'after a test card')
    expect_error('IMPORT TIFFile=x.tif', 'leave out IMPORT')
    expect_error('test transfer vgs.stop=1', 'needs vds=')
    expect_error('test transfer vds=1 vgs.stop=2 vd=1', 'not vd')
    expect_error('test transfer vds=1 vgs.stop=2', 'Add CONTACT cards')
    expect_error('CONTACT Type=OhmicContact ID=d\ntest output vgs=1 vds.stop=1\ntest output vgs=2 vds.stop=1',
                 'its own prefix')


def lookup():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / 'genius').mkdir()
        (tmp / 'process.in').write_text('mask name=A gds=1/0\n')
        (tmp / 'genius' / 'nmos.inp').write_text('physics\n')
        layout = tmp / 'devices.json'
        layout.write_text('{"devices": {"nmos": {}, "nmos_l2": {"genius": "nmos.inp"}, "sd": {},'
                          ' "bad": {"genius": "none.inp"}}}')
        file = tmp / 'genius' / 'nmos.inp'
        assert device_deck.device_file(tmp / 'process.in', layout, 'nmos') == file
        assert device_deck.device_file(tmp / 'process.in', layout, 'nmos_l2') == file
        assert device_deck.device_file(tmp / 'process.in', layout, 'sd') is None
        try:
            device_deck.device_file(tmp / 'process.in', layout, 'bad')
            raise AssertionError('a named file that does not exist must be an error')
        except ValueError:
            pass
        assert device_deck.is_device_file(file) and device_deck.process_deck(file) == tmp / 'process.in'


def examples():
    """Every default device of the shipped flows: its Genius file parses, its contacts are labels of its cut."""
    count = 0
    for flow in ('rit_advcmos2014', 'rit_subcmos2014', 'rit_pmos150', 'ucbcmos161'):
        process = ROOT / 'decks' / flow / 'process.in'
        layout = ROOT / 'decks' / flow / 'layout/devices.json'
        data, devices = maskdeck.read_devices(layout)
        chosen = data['default_devices']
        assert set(chosen) <= set(devices), flow
        project = deck_project(process, process.read_text(encoding='utf-8'), layout, chosen)
        for device in chosen:
            tests = device_spec(project, device).tests
            assert tests or device.endswith('_sd'), (flow, device)   # only the profile monitors are process-only
            count += bool(tests)
        validate_project(project, cases=[{'device': device} for device in chosen])
    pmos = device_deck.parse((ROOT / 'decks/rit_advcmos2014/genius/pmos.inp').read_text())
    assert next(item for item in pmos.contacts if item['name'] == 'gate')['work_function'] == 5.29   # p+ poly
    print(f'device files: parsing, lookup, and {count} example devices with electrical tests OK')


def first_solve():
    """The coupled equations start from a Poisson solution; the file's own METHOD card returns for everything after."""
    from electrical import classical_start, quantum_start
    method = 'METHOD Type=DDML1 NS=Basic LS=GMRES PC=ASMILU2 MaxIteration=30'
    deck = f'{method}\nPMI Region=si Type=Mobility\nSOLVE Type=Equilibrium\nSOLVE Type=DCSWEEP VScan=d\nEND\n'
    assert classical_start(deck).splitlines() == [
        method, 'PMI Region=si Type=Mobility', 'METHOD Type=Poisson NS=Basic LS=GMRES PC=ASMILU2 MaxIteration=100',
        'SOLVE Type=EQUILIBRIUM', method, 'SOLVE Type=Equilibrium', 'SOLVE Type=DCSWEEP VScan=d', 'END']
    quantum = quantum_start(deck.replace('DDML1', 'QDDM'))
    assert quantum.count('Type=Poisson') == 1 and classical_start(quantum) == quantum   # it has its own start
    loaded = deck.replace('SOLVE Type=Equilibrium\n', '')
    assert classical_start(loaded) == loaded                                            # no equilibrium solve first


def leakage():
    """Every leakage switch of the physics card: form -> card -> models -> Genius cards, and back into the form."""
    from contact_export import SRH_OFF, DeviceModels, add_leakage, leakage_cards
    import genius_specs
    from electrical import keep_models
    form = {field['name']: field['default'] for field in genius_specs.physics_form({})}
    assert genius_specs.physics_card(form) == 'physics'                 # the defaults write nothing
    assert leakage_cards('si', ['ox_to_si'], DeviceModels()) == ([], [])
    switched = {'srh': 'off', 'srh_tau': '1e-06', 'auger': 'off', 'tat': 'nonlocal', 'bbt': 'nonlocal', 'impact': 'on', 'dit': '1e+11',
                'surface_recomb': '100', 'gate_tunneling': 'direct', 'hot_carrier': 'on', 'schottky_tunneling': 'off'}
    assert switched.keys() <= form.keys(), switched.keys() - form.keys()
    for name, value in switched.items():
        card = genius_specs.physics_card(dict(form, **{name: value}))
        assert card.startswith(f'physics {name}='), card
        back = {f['name']: f['default'] for f in genius_specs.physics_form(genius_specs.file_physics(card))}
        changed = {key for key in form if back[key] != form[key]}
        assert changed == {name}, (card, changed)
        models = device_deck.parse(card).models
        if name not in ('dit', 'schottky_tunneling'):                   # those two are written with traps and contacts
            assert leakage_cards('si', ['ox_to_si'], models) != ([], []), card
    for word, model in (('on', ['TAT=hurkx']), ('hurkx', ['TAT=hurkx']), ('nonlocal', ['TAT=nonlocal']), ('off', [])):     # on: files of 2026
        assert leakage_cards('si', [], device_deck.parse(f'physics tat={word}').models)[1] == model, word
    for card in ('physics bbt=hurkx bbt_constants=indirect', 'physics bbt=local bbt_constants=indirect'):
        cards, words = leakage_cards('si', [], device_deck.parse(card).models)
        assert 'real<P.BTBT>=2.5' in cards[0] and len(cards) == 1, cards
        assert genius_specs.physics_card({f['name']: f['default'] for f in genius_specs.physics_form(genius_specs.file_physics(card))}) == card
    assert f'{SRH_OFF:g}' in leakage_cards('si', [], DeviceModels(srh=False))[0][0]
    # the header of the 3D route gets the same settings, once
    head = ('BOUNDARY Type=InsulatorInterface ID=ox_to_si QF=1e10\nMODEL Region=si Fermi=false BBT=hurkx\n'
            'MODEL Region=poly Fermi=false\n')
    models = device_deck.parse('physics tat=on bbt=hurkx impact=on surface_recomb=100').models
    full = add_leakage(head, 'si', models)
    assert add_leakage(full, 'si', models) == full and add_leakage(head, 'si', DeviceModels()) == head
    line = next(line for line in full.splitlines() if line.startswith('MODEL Region=si'))
    assert 'TAT=hurkx' in line and line.count('BBT=') == 1 and 'MODEL Region=poly Fermi=false' in full.splitlines()
    # a test's own MODEL card must not reset the header's settings (including lowercase region=)
    kept = keep_models(full, 'MODEL Region=si II=Local II.Force=GradQf')
    assert 'TAT=hurkx' in kept and 'BBT=hurkx' in kept and kept.lower().count('ii=local') == 1, kept
    kept_ci = keep_models(full.replace('MODEL Region=si', 'model region=SI'), 'model region=si II=Local')
    assert 'TAT=hurkx' in kept_ci and 'BBT=hurkx' in kept_ci, kept_ci
    # a gate current is solved with the device, whatever the gate is: ideal, polysilicon, or a line of the mesh, in 2D and 3D
    for card in ('gate_tunneling=direct', 'gate_tunneling=fn poly_depletion=on', 'hot_carrier=on poly_depletion=on silicide_resistive=on'):
        words = leakage_cards('si', [], device_deck.parse('physics ' + card).models)[1]
        assert words.count('Tunneling.SelfConsistent=true') == 1, (card, words)
    import tempfile
    import fab_3d
    with tempfile.TemporaryDirectory() as tmp:
        case = Path(tmp)
        mesh_dir = case / fab_3d.MESH_DIR
        mesh_dir.mkdir(parents=True)
        (mesh_dir / fab_3d.MESH).write_text('r 1 Silicon silicon\np 0 0 0\n', encoding='utf-8')
        (mesh_dir / 'device.inp').write_text('BOUNDARY Type=OhmicContact ID=gate\nMODEL Region=silicon Fermi=false\n'
                                             'METHOD Type=DDML1\nSOLVE Type=EQUILIBRIUM\nEND\n', encoding='utf-8')
        runs = fab_3d.test_decks(case, 'physics gate_tunneling=direct poly_depletion=on fermi=on\nCONTACT Type=GateContact ID=gate WorkFunction=4.17\n'
                                       'test transfer vds=0.05 vgs.stop=1\n', 'd.genius')
        assert len(runs) == 1 and 'Fermi=true Dir.Tunneling=true Tunneling.SelfConsistent=true' in runs[0][2], runs[0][2]
    expect_error('physics tat=on srh=off', 'needs srh=on')
    expect_error('physics tat=maybe', 'on or off')
    expect_error('physics bbt=nonlocal bbt_constants=indirect', 'has these constants already')
    expect_error('physics tat=nonlocal self_heating=lattice', 'do not work with self_heating')
    for card in ('physics bbt=nonlocal', 'physics tat=nonlocal'):           # a path needs the 2D mesh
        try:
            fab_3d.mesh_argv(Path('s'), Path('d'), Path('l'), 'nmos', {}, device_deck.parse(card).models)
        except ValueError as error:
            assert '2D only' in str(error)
        else:
            raise AssertionError(card + ' accepted in 3D')
    expect_error('physics gate_tunneling=yes', 'gate_tunneling= is one of')
    expect_error('physics srh_tau=0', 'SRH lifetime')
    expect_error('CONTACT Type=OhmicContact ID=d\ntest bvdss vds.stop=3 impact=nonlocal', 'local or existing')
    expect_error('physics quantum=on\nCONTACT Type=OhmicContact ID=d\ntest cv vg.start=-1 vg.stop=1 freq=1e6', 'vandort=on')
    expect_error('physics quantum=on\nCONTACT Type=OhmicContact ID=d\ntest ac vgs=1 vds=1', 'vandort=on')
    print('leakage switches: form, card and Genius cards OK')


HEAD = """GLOBAL TExternal=300 DopingScale=1e18
IMPORT TIFFile="device.tif"
CONTACT Type=GateContact ID=gate WorkFunction=4.17 Res=0 Cap=0 Ind=0
CONTACT Type=OhmicContact ID=source Res=40 Cap=0 Ind=0
CONTACT Type=OhmicContact ID=drain Res=40 Cap=0 Ind=0
BOUNDARY Type=OhmicContact ID=body Res=0 Cap=0 Ind=0
MODEL Region=si Fermi=true
METHOD Type=DDML1 NS=Basic LS=MUMPS Damping=Potential MaxIteration=60
"""
MOS = 'CONTACT Type=OhmicContact ID=source\nCONTACT Type=OhmicContact ID=drain\nCONTACT Type=OhmicContact ID=body Label=backside\n'


def contents(text, head=HEAD, regions=('si', 'ox', 'gate'), options=''):
    """{prefix: Genius deck} of the first test of a device file"""
    from implant_study import test_contents
    deck = device_deck.parse(MOS + text)
    item = deck.tests[0]
    return dict(test_contents(item['kind'], item['values'], [], head, options, deck.models, regions, 'body'))


def temperature():
    """the ambient temperature, self-heating with its heat path, and tests at several temperatures"""
    import thermal
    deck, = contents('physics temp=350\ntest transfer vds=0.05 vgs.stop=1').values()
    assert deck.splitlines()[0] == 'GLOBAL DopingScale=1e18 TExternal=350' and 'Thermal.Res' not in deck and 'DDML2' not in deck
    assert thermal.ambient_of(deck) == 350 and thermal.ambient_of('GLOBAL T=290 DopingScale=1\n') == 290
    # T= is Genius's short form of TExternal=: a second one would win or lose by its place in the card
    deck, = contents('physics temp=350\ntest transfer vds=0.05 vgs.stop=1', HEAD.replace('TExternal', 'T')).values()
    assert deck.splitlines()[0] == 'GLOBAL DopingScale=1e18 TExternal=350'
    for level, solver, semi in (('lattice', 'DDML2', 'Tl'), ('energy', 'EBML3', 'ALL')):
        deck, = contents(f'physics self_heating={level} rth=2e4\ntest transfer vds=0.05 vgs.stop=1', options='MODEL Region=si II=Local').values()
        lines = deck.splitlines()
        assert 'BOUNDARY Type=OhmicContact ID=body Res=0 Cap=0 Ind=0 Thermal.Res=20000' in lines, deck
        # a region without a level stays at the ambient temperature, and a second MODEL card of a region resets the first
        cards = [line for line in lines if line.startswith('MODEL Region=si')]
        assert len(cards) == 2 and all(f'EB.Level={semi}' in card and 'Fermi=true' in card for card in cards), cards
        assert {'MODEL Region=ox EB.Level=Tl', 'MODEL Region=gate EB.Level=Tl'} <= set(lines), deck
        # the isothermal start (Poisson, DDML1) comes first, then every solve is with temperature
        kinds = [line.split('Type=')[1].split()[0] for line in lines if line.startswith('METHOD')]
        assert kinds[-1] == solver and set(kinds) <= {'Poisson', 'DDML1', solver}, kinds
    found = contents('test transfer vds=0.05 vgs.stop=1 temps=400,300 prefix=id')
    assert list(found) == ['id_300K', 'id_400K'], list(found)
    assert 'TExternal=400' in found['id_400K'] and '"temps_of":"id"' in found['id_400K'].replace(' ', '')
    for text, fragment in (('physics self_heating=on', 'self_heating= is one of'), ('physics rth=100', 'needs self_heating='),
                           ('physics self_heating=lattice quantum=on', 'does not work with quantum='), ('physics temp=20', 'between 77 and 800'),
                           (MOS + 'test transfer vds=0.05 vgs.stop=1 temps=300', 'between 2 and 8'),
                           (MOS + 'test transfer vds=0.05 vgs.stop=1 temps=300,hot', 'numbers separated by commas'),
                           (MOS + 'test transfer vds=0.05 vgs.stop=1 temps=300,400 prefix=id\ntest diode anode=drain cathode=body prefix=id_400K', 'its own prefix=')):
        expect_error(text, fragment)
    for text, head, fragment in (('physics self_heating=lattice\n', HEAD.replace('ID=body', 'ID=bulk'), 'wafer backside'),
                                 ('physics self_heating=lattice\n', HEAD.replace('ID=source', 'ID=source Majority.Only=true'), 'internal')):
        try:
            contents(text + 'test transfer vds=0.05 vgs.stop=1', head)
        except ValueError as error:
            assert fragment in str(error), error
        else:
            raise AssertionError(fragment)
    print('temperature, self-heating and temps= OK')


def table(path, names, rows):
    """a Genius .dat table"""
    path.write_text(''.join(f'#\t{k}\t{name}\n' for k, name in enumerate(names, 1))
                    + ''.join(' '.join(f'{v:.9e}' for v in row) + '\n' for row in rows), encoding='utf-8')


def time_dependent():
    """cards and results of the tests in time, on curves whose answer is known"""
    import math
    import json
    from electrical import MARKER, ac_result, specification
    import time_tests
    deck, = contents('test transient v.high=2 bias=1').values()
    source, attach = (next(line for line in deck.splitlines() if line.startswith(word)) for word in ('VSOURCE Type=VPULSE', 'ATTACH Electrode=gate'))
    assert 'Vlo=0 Vhi=2' in source and 'Tr=2e-11' in source and attach.endswith('VApp=V_pulse') and 'ATTACH Electrode=drain VApp=V_drain' in deck
    assert 'TS=BDF2' in deck and 'Damping=No' in deck.split('TRANSIENT')[0].splitlines()[-2], deck
    deck, = contents('test see bias=2 let=10 x=1.5 angle=30').values()
    # the strike's charge must not depend on the time steps: first order in time
    assert 'Dir.x=0.5' in deck and 'TS=BDF1' in deck and 'particle.gen=true' in deck, deck
    deck, = contents('test optical contact=drain bias=2').values()
    assert deck.count('optical.gen=true') == 2 and 'Envelop=L_pulse' in deck
    deck, = contents('test inverter vdd=2 load=1e5 cap=1e-14').values()
    assert 'CONTACT Type=OhmicContact ID=drain Res=100040 Cap=1e-14' in deck and 'ID=source Res=40' in deck, deck
    for text, fragment in (('transient v.high=0', 'must differ'), ('transient v.high=1 t.stop=1e-12', 'after the end of the pulse'),
                           ('transient contact=drain sense=drain v.high=1 bias=2', 'leave it out'), ('see bias=2 let=0 x=1', 'must be positive'),
                           ('see bias=2 let=1 x=1 angle=90', 'between -90 and 90'), ('see bias=2 let=1 x=1 t.stop=1e-12', 'after the strike'),
                           ('optical contact=drain bias=2 wavelength=5', 'between 0.2 and 1.2'), ('inverter vdd=0 load=1e4', 'not zero'),
                           ('inverter vdd=1 load=1e4 drain=gate', 'distinct')):
        try:
            contents('test ' + text)
        except ValueError as error:
            assert fragment in str(error), (fragment, error)
        else:
            raise AssertionError(fragment)
    expect_error('test see bias=2', 'let')
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        # a strike without a position goes through the middle of the struck contact: metal or part of the outline, 2D and 3D
        square = [(0, 0), (1, 0), (1, 2), (0, 2), (3, 0), (3, 2)]
        lines = ['h TIF V1.2.1 x', *(f'c {k} {x} {y} 0' for k, (x, y) in enumerate(square, 1)), 'e 1 1 2 0', 'e 2 3 4 0', 'e 3 2 5 0',
                 'e 4 5 6 0', 'r 1 Si si', 'b 1', 'b 2', 'r 2 Elec drain', 'b 3', 'b 4', 'i 3 Vacuum body 0', 'j 2', 't 1 1 1 2 3 0 0 0']
        (work / 'two.tif').write_text('\n'.join(lines) + '\n', encoding='utf-8')
        column = [(x, y, z) for z in (0, .5) for x, y in square]
        lines = ['h TIF3D V1.1', *(f'c {k} {x} {y} {z}' for k, (x, y, z) in enumerate(column, 1)), 'r 1 Silicon si', 'r 2 Elec drain', 'i 1 body 1',
                 'q 1 3 4 10 9 1', 'p 1 1 1 2 3 7 8 9', 'p 2 2 2 5 3 8 11 9', 'p 3 2 5 6 3 11 12 9']
        (work / 'three.tif3d').write_text('\n'.join(lines) + '\n', encoding='utf-8')
        at = lambda mesh, contact, **more: [float(time_tests.aimed(time_tests.SEE, {'contact': contact, **more}, work / mesh)[k]) for k in 'xz']  # noqa: E731
        assert at('two.tif', 'drain') == [2, 0] and at('two.tif', 'body') == [.5, 0]
        assert at('three.tif3d', 'drain') == [2, .25] and at('three.tif3d', 'body') == [.5, .25] and at('three.tif3d', 'drain', z='.1') == [2, .1]
        assert time_tests.aimed(time_tests.SEE, {'contact': 'gone', 'x': '1'}, work / 'two.tif') == {'contact': 'gone', 'x': '1'}
        # a strike: charge q in an exponential spike on a dark current
        step, tau, q = 1e-13, 5e-12, 2e-15
        rows = [(k*step, 1e-12 + (q/tau*math.exp(-(k*step - 1e-12)/tau)*tau/step*(1 - math.exp(-step/tau)) if k > 10 else 0)) for k in range(1, 1200)]
        table(work / 'see.dat', ['Time [s]', 'I(drain) [A]', 'I(source) [A]'], [(t, i, -i) for t, i in rows])
        (work / 'run.log').write_text('Particle creates 4e-15 C in the device\n', encoding='utf-8')
        out = time_tests.see_result(work, {'prefix': 'see', 'y': 'I(drain) [A]'})
        assert abs(out['Q_coll_C']/(q*math.exp(-step/tau)) - 1) < .03 and abs(out['collected'] - out['Q_coll_C']/4e-15) < 1e-12 and out['kcl_error'] == 0, out
        # an inverter with a known transfer curve: Vout = VDD - R I
        vdd, load = 2.0, 1e5
        vin = [k*.01 for k in range(201)]
        curve = [vdd/2*(1 - math.tanh(4*(v - 1))) for v in vin]
        table(work / 'inv.dat', ['Vapp(gate) [V]', 'Vapp(drain) [V]', 'P(drain) [V]', 'I(drain) [A]'], [(v, vdd, o, (vdd - o)/load) for v, o in zip(vin, curve)])
        out = time_tests.inverter_result(work, {'prefix': 'inv', 'drain': 'drain', 'gate': 'gate', 'vdd_V': vdd, 'load_ohm': load})
        edge = math.acosh(2)/4       # the gain of the curve is 1 here from its middle
        assert abs(out['VM_V'] - 1) < 1e-6 and abs(out['gain_max'] - 4) < .01, out
        assert abs(out['VIL_V'] - (1 - edge)) < 2e-3 and abs(out['VIH_V'] - (1 + edge)) < 2e-3, out
        # a metal gate has a boundary, and a column, with every insulator it touches: the terminal is their sum
        f, c = [1.0, 1e6, 1e9], {'gate[gate_to_Oxide]': 3e-15, 'gate[gate_to_Nitride]': 1e-15, 'drain': -2e-15, 'source': -2e-15}
        for k, port in enumerate(('gate[gate_to_Oxide]', 'drain', 'source'), 1):
            table(work / f'ac_port{k}.dat', ['Freq [Hz]'] + [f'{part}({port},{name}) [{unit}]' for name in c for part, unit in (('G', 'S'), ('C', 'F'))],
                  [(hz, *(x for name in c for x in (1e-6 if name == 'drain' else -1e-6 if name == 'source' else 0.0, c[name]))) for hz in f])
        out = ac_result(work, {'prefix': 'ac', 'gate': 'gate', 'drain': 'drain', 'source': 'source', 'Vgs_V': 1, 'Vds_V': 1, 'z0_ohm': 50, 'width': 10})
        assert abs(out['Cgg_F'] - 4e-15) < 1e-21 and out['current_sum_error'] < 1e-9, out
        # the summary over the temperatures
        import thermal
        for kelvin, vt, off in ((300, .5, 1e-12), (350, .46, 1e-12*math.exp(1.0/thermal.BOLTZMANN*(1/300 - 1/350)))):
            case = work / f'electrical/id_{kelvin}K/case-001'
            case.mkdir(parents=True)
            table(case / f'id_{kelvin}K.dat', ['Vapp(gate) [V]', 'I(drain) [A]'], [(0, off), (1, 1e-4)])
            (case / f'id_{kelvin}K.measurement.json').write_text(json.dumps({
                'kind': MEASUREMENTS[1], 'simulator_status': 'Completed', 'x': 'Vapp(gate) [V]', 'y': 'I(drain) [A]',
                'curves': [{'name': 'I', 'file': f'id_{kelvin}K.dat'}], 'result': {'VT_V': vt, 'Ioff_A': off, 'Ioff_Vgs_V': 0.0}}), encoding='utf-8')
        path = thermal.summary(work / 'electrical', 'id', [300, 350])
        report = json.loads(path.read_text(encoding='utf-8'))
        result = report['result']
        plots = [(item['label'], json.loads((path.parent / item['file']).read_text(encoding='utf-8'))) for item in report['reports']]
        assert [(label, plot['log_y'], [c['y'] for c in plot['curves']]) for label, plot in plots] == [
            ('V against T', False, ['VT [V]']), ('I against T', True, ['Ioff [A]'])], plots
        assert abs(result['dVT_dT_mV_K'] + .8) < 1e-9 and abs(result['Ea_eV'] - 1) < 1e-6 and result['Ea_at_V'] == 0, result
    meta = specification(next(line for line in deck.splitlines() if line.startswith(MARKER)))
    assert meta['kind'] == time_tests.INVERTER and meta['contact_res_ohm'] == 40, meta
    print('tests in time: cards, results and the temperature summary OK')


if __name__ == '__main__':
    parsing()
    temperature()
    time_dependent()
    lookup()
    examples()
    first_solve()
    leakage()
