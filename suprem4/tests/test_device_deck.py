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
    switched = {'srh': 'off', 'srh_tau': '1e-06', 'auger': 'off', 'tat': 'on', 'bbt': 'hurkx', 'impact': 'on', 'dit': '1e+11',
                'surface_recomb': '100', 'gate_tunneling': 'direct', 'hot_carrier': 'on', 'schottky_tunneling': 'off'}
    assert switched.keys() <= form.keys(), switched.keys() - form.keys()
    for name, value in switched.items():
        if name == 'tat':
            assert 'TAT=hurkx' in leakage_cards('si', [], device_deck.parse('physics tat=on').models)[1]
        card = genius_specs.physics_card(dict(form, **{name: value}))
        assert card.startswith(f'physics {name}='), card
        back = {f['name']: f['default'] for f in genius_specs.physics_form(genius_specs.file_physics(card))}
        changed = {key for key in form if back[key] != form[key]}
        assert changed == {name}, (card, changed)
        models = device_deck.parse(card).models
        if name not in ('dit', 'schottky_tunneling'):                   # those two are written with traps and contacts
            assert leakage_cards('si', ['ox_to_si'], models) != ([], []), card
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
    # 3D route refuses gate_tunneling / hot_carrier when the gate is not a region CONTACT
    import tempfile
    import fab_3d
    with tempfile.TemporaryDirectory() as tmp:
        case = Path(tmp)
        mesh_dir = case / fab_3d.MESH_DIR
        mesh_dir.mkdir(parents=True)
        (mesh_dir / fab_3d.MESH).write_text('r 1 Silicon silicon\np 0 0 0\n', encoding='utf-8')
        tpl = ('BOUNDARY Type=GateContact ID=gate WorkFunction=4.17\n'
               'MODEL Region=silicon Fermi=false\nMETHOD Type=DDML1\nSOLVE Type=EQUILIBRIUM\nEND\n')
        (mesh_dir / 'device.inp').write_text(tpl, encoding='utf-8')
        deck = ('physics gate_tunneling=direct\nCONTACT Type=GateContact ID=gate WorkFunction=4.17\n'
                'test transfer vds=0.05 vgs.stop=1\n')
        try:
            fab_3d.test_decks(case, deck, 'd.genius')
        except ValueError as err:
            assert 'gate conductor drawn' in str(err), err
        else:
            raise AssertionError('3D gate_tunneling on BOUNDARY gate must be refused')
        (mesh_dir / 'device.inp').write_text(tpl.replace('BOUNDARY Type=GateContact', 'CONTACT Type=GateContact'), encoding='utf-8')
        assert len(fab_3d.test_decks(case, deck, 'd.genius')) == 1
    expect_error('physics tat=on srh=off', 'needs srh=on')
    expect_error('physics gate_tunneling=yes', 'gate_tunneling= is one of')
    expect_error('physics srh_tau=0', 'SRH lifetime')
    expect_error('physics gate_tunneling=fn poly_depletion=on', 'poly_depletion=on')
    expect_error('physics hot_carrier=on poly_depletion=on', 'poly_depletion=on')
    expect_error('CONTACT Type=OhmicContact ID=d\ntest bvdss vds.stop=3 impact=nonlocal', 'local or existing')
    expect_error('physics quantum=on\nCONTACT Type=OhmicContact ID=d\ntest cv vg.start=-1 vg.stop=1 freq=1e6', 'vandort=on')
    expect_error('physics quantum=on\nCONTACT Type=OhmicContact ID=d\ntest ac vgs=1 vds=1', 'vandort=on')
    print('leakage switches: form, card and Genius cards OK')


if __name__ == '__main__':
    parsing()
    lookup()
    examples()
    first_solve()
    leakage()
