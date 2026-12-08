import fcntl
import json
from threading import Event, Lock, Thread

from .test_catalog_server import _catalog
from .test_dataset import _write_empty_rawphot, _write_rawphot
import sdf.catalog_sync


def _publish_export_generation(root, generation, packages):
    manifest = root / 'export-{}-manifest.json'.format(generation)
    manifest.write_text(json.dumps({
        'schema': 'sdb-fit-package-export',
        'packages': [
            {'directory': package, 'status': 'completed'}
            for package in packages
        ],
    }), encoding='utf-8')
    (root / '.sdb-export-generation.json').write_text(json.dumps({
        'schema': 'sdb-export-generation',
        'schema_version': 1,
        'generation': generation,
        'manifest': manifest.name,
    }), encoding='utf-8')


def test_sync_takes_process_lock_before_export_lock(tmp_path):
    service = _catalog(tmp_path)
    synchronizer = sdf.catalog_sync.CatalogSynchronizer(service)
    gate = Lock()
    attempted = Event()
    finished = Event()
    gate.acquire()

    class ObservedLock:
        def __enter__(self):
            attempted.set()
            gate.acquire()

        def __exit__(self, exc_type, exc_value, traceback):
            gate.release()

    service.export_sync_lock = ObservedLock()

    def sync():
        synchronizer.sync()
        finished.set()

    thread = Thread(target=sync, daemon=True)
    thread.start()
    assert attempted.wait(1)
    try:
        with (tmp_path / '.sdb-export.lock').open('a+') as stream:
            fcntl.flock(
                stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB
            )
            fcntl.flock(stream.fileno(), fcntl.LOCK_UN)
    finally:
        gate.release()
    thread.join(1)
    assert finished.is_set()


def test_sync_waits_while_sdb_export_lock_is_held(tmp_path):
    service = _catalog(tmp_path)
    synchronizer = sdf.catalog_sync.CatalogSynchronizer(service)
    rawphot = tmp_path / 'package' / 'target-rawphot.txt'
    rawphot.write_text(rawphot.read_text() + '\n', encoding='utf-8')

    with (tmp_path / '.sdb-export.lock').open('a+') as stream:
        fcntl.flock(stream.fileno(), fcntl.LOCK_EX)
        result = synchronizer.sync()

    assert result['export_busy'] is True
    assert result['changed'] == ()
    assert service.state.jobs() == ()


def test_sync_indexes_and_queues_new_exported_package(tmp_path):
    service = _catalog(tmp_path)
    synchronizer = sdf.catalog_sync.CatalogSynchronizer(service)
    package = tmp_path / 'new-package'
    package.mkdir()
    _write_rawphot(
        package / 'new-rawphot.txt', sdbid='sdb-new', main_id='HD 999'
    )

    result = synchronizer.sync()

    assert result['added'] == ('new-package',)
    assert len(result['queued']) == 1
    assert service.package('new-package')['status'] == 'unfit'
    assert service.state.jobs()[0].actor == 'sdf watcher'
    assert service.state.last_actor() is None


def test_sync_skips_export_with_no_usable_observations(tmp_path):
    service = _catalog(tmp_path)
    synchronizer = sdf.catalog_sync.CatalogSynchronizer(service)
    empty = tmp_path / 'a-empty'
    valid = tmp_path / 'z-valid'
    empty.mkdir()
    valid.mkdir()
    _write_empty_rawphot(empty / 'target-rawphot.txt', 'sdb-empty', 'HD 998')
    _write_rawphot(valid / 'target-rawphot.txt', sdbid='sdb-valid', main_id='HD 999')
    _publish_export_generation(tmp_path, 1, (empty.name, valid.name))

    result = synchronizer.sync()

    assert result['added'] == (empty.name, valid.name)
    assert len(result['queued']) == 1
    assert [job.package_path for job in service.state.jobs()] == [str(valid)]

    (empty / 'target-rawphot.txt').unlink()
    _write_rawphot(empty / 'target-rawphot.txt', sdbid='sdb-empty', main_id='HD 998')
    _publish_export_generation(tmp_path, 2, (empty.name,))

    recovered = synchronizer.sync()
    assert recovered['changed'] == (empty.name,)
    assert len(recovered['queued']) == 1
    assert [job.package_path for job in service.state.jobs()] == [str(empty), str(valid)]


def test_startup_autofit_uses_existing_generation_and_refreshes_old_input(tmp_path):
    service = _catalog(tmp_path)
    before = service.package('package')['input_fingerprint']
    rawphot = tmp_path / 'package' / 'target-rawphot.txt'
    rawphot.unlink()
    _write_rawphot(rawphot, flux=2.0)
    _publish_export_generation(tmp_path, 1, ('package',))
    synchronizer = sdf.catalog_sync.CatalogSynchronizer(service)

    assert synchronizer.sync()['queued'] == ()
    result = synchronizer.sync(autofit_existing=True)

    assert len(result['queued']) == 1
    assert service.package('package')['input_fingerprint'] != before
    assert synchronizer.sync(autofit_existing=True)['queued'] == ()


def test_startup_autofit_retries_busy_export_and_sync_failure(
        tmp_path, monkeypatch, caplog):
    service = _catalog(tmp_path)
    _publish_export_generation(tmp_path, 1, ('package',))
    synchronizer = sdf.catalog_sync.CatalogSynchronizer(service)
    stop = Event()
    original = synchronizer.sync
    attempted = []

    def sync(*, autofit_existing, **kwargs):
        attempted.append(autofit_existing)
        if len(attempted) == 1:
            return {'export_busy': True}
        if len(attempted) == 2:
            raise RuntimeError('transient sync failure')
        if len(attempted) == 4:
            stop.set()
        return original(autofit_existing=autofit_existing, **kwargs)

    monkeypatch.setattr(synchronizer, 'sync', sync)
    synchronizer.run(stop, poll_seconds=0, autofit_existing=True)

    assert attempted == [True, True, True, False]
    assert len(service.state.jobs()) == 1
    assert 'Export watcher sync failed; will retry' in caplog.text


def test_sync_uses_export_generation_without_rescanning_tree(
        tmp_path, monkeypatch):
    service = _catalog(tmp_path)
    synchronizer = sdf.catalog_sync.CatalogSynchronizer(service)
    package = tmp_path / 'new-package'
    package.mkdir()
    _write_rawphot(
        package / 'new-rawphot.txt', sdbid='sdb-new', main_id='HD 999'
    )
    _publish_export_generation(tmp_path, 1, ('new-package',))
    monkeypatch.setattr(
        synchronizer, '_scan_signatures',
        lambda: (_ for _ in ()).throw(AssertionError('full scan used')),
    )

    result = synchronizer.sync()
    unchanged = synchronizer.sync()

    assert result['added'] == ('new-package',)
    assert len(result['queued']) == 1
    assert unchanged == {
        'added': (), 'changed': (), 'removed': (), 'queued': (),
        'export_busy': False,
    }


def test_sync_falls_back_to_full_scan_when_manifest_is_missing(
        tmp_path, monkeypatch):
    service = _catalog(tmp_path)
    synchronizer = sdf.catalog_sync.CatalogSynchronizer(service)
    package = tmp_path / 'new-package'
    package.mkdir()
    _write_rawphot(
        package / 'new-rawphot.txt', sdbid='sdb-new', main_id='HD 999'
    )
    (tmp_path / '.sdb-export-generation.json').write_text(json.dumps({
        'schema': 'sdb-export-generation',
        'schema_version': 1,
        'generation': 7,
        'manifest': 'export-7-manifest.json',
    }), encoding='utf-8')
    scans = 0
    original = synchronizer._scan_signatures

    def observed_scan():
        nonlocal scans
        scans += 1
        return original()

    monkeypatch.setattr(synchronizer, '_scan_signatures', observed_scan)

    result = synchronizer.sync()

    assert scans == 1
    assert result['added'] == ('new-package',)


def test_sync_refreshes_changed_input_without_duplicate_active_job(tmp_path):
    service = _catalog(tmp_path)
    synchronizer = sdf.catalog_sync.CatalogSynchronizer(service)
    service.queue_package('package', actor='Grant')
    rawphot = tmp_path / 'package' / 'target-rawphot.txt'
    rawphot.write_text(rawphot.read_text() + '\n', encoding='utf-8')

    result = synchronizer.sync()

    assert result['changed'] == ('package',)
    assert result['queued'] == ()
    assert len(service.state.jobs()) == 1


def test_input_signature_tracks_spectral_manifest_and_asset(tmp_path):
    package = tmp_path / 'package'
    spectra = package / 'spectra'
    spectra.mkdir(parents=True)
    _write_rawphot(
        package / 'target-rawphot.txt', sdbid='sdb-test', main_id='HD 123',
    )
    spectrum = spectra / 'irs.csv'
    spectrum.write_text('wavelength,flux,error\n8,1,0.1\n', encoding='utf-8')
    manifest = package / 'spectra.yml'
    manifest.write_text('version: 1\nspectra: []\n', encoding='utf-8')

    first = sdf.catalog_sync._input_signature(package)
    spectrum.write_text(
        spectrum.read_text(encoding='utf-8') + '9,1.1,0.1\n',
        encoding='utf-8',
    )
    second = sdf.catalog_sync._input_signature(package)
    manifest.write_text(
        manifest.read_text(encoding='utf-8') + '# changed\n',
        encoding='utf-8',
    )
    third = sdf.catalog_sync._input_signature(package)

    assert second != first
    assert third != second


def test_input_signature_tracks_search_identities(tmp_path):
    package = tmp_path / 'package'
    package.mkdir()
    _write_rawphot(
        package / 'target-rawphot.txt',
        sdbid='sdb-test', main_id='HD 123',
    )

    initial = sdf.catalog_sync._input_signature(package)
    (package / 'identities.yml').write_text(
        'version: 1\ntargets: {}\n', encoding='utf-8'
    )

    assert sdf.catalog_sync._input_signature(package) != initial
