"""Check both orientations, exact top-entry timing, plotting and accepted steps."""
import csv
import json
from pathlib import Path
import tempfile
import unittest
import numpy as np
from tests_mixture import config,build
from result_store import ResultData,top_indices
from result_slices import ROOT_NAME,SPACE,TIME,write_slices,collect_top_membership,reaction_folder
from slice_browser import load_map,make_map


class Slices(unittest.TestCase):
    def test_roundtrip_orientation_and_tensor_and_top_first_entry(self):
        c=config();c['cells']=2;c['thickness_cm']=1.;c['processes']['electron_ionization']=True
        m=build(c);m.solve()
        # Manufacture a controlled late onset in stored rates only, to test export semantics.
        for snap in m.snapshots:snap['events'][:]=0
        m.snapshots[1]['events'][1,0]=9.
        m.snapshots[2]['events'][0,0]=1.
        with tempfile.TemporaryDirectory() as folder:
            m.export(folder);data=ResultData(folder);root=Path(folder)/ROOT_NAME
            manifest=json.loads((root/'manifest.json').read_text(encoding='utf-8'));cats={r['path']:r for r in manifest['categories']}
            t,x,z=load_map(root,cats['концентрации_уровней'],0);np.testing.assert_array_equal(z,data['n_cm3'][:,:,0]);np.testing.assert_array_equal(t,data['time_s']);np.testing.assert_array_equal(x,data['position_cm'])
            _,_,z=load_map(root,cats['фазовые_распределения_электронов'],indices=(0,0));np.testing.assert_array_equal(z,data['electrons_cm3'][:,:,0,0])
            cat=cats['топ5_реакций/'+reaction_folder(0,data.reactions[0])];self.assertEqual(cat['start_index'],1)
            p=root/cat['path'];self.assertFalse((p/SPACE/'t_000000.csv').exists())
            with (p/TIME/'cell_000001.csv').open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f,delimiter=';'))
            self.assertEqual([int(r['time_index']) for r in rows],[1,2]);self.assertEqual(float(rows[0]['rate_cm3_s']),0);self.assertEqual(rows[0]['best_rank'],'');self.assertEqual(float(rows[1]['rate_cm3_s']),1)
            t,x,z=load_map(root,cat,0);np.testing.assert_array_equal(z,[[0,9],[1,0]])
            fig=make_map(t,x,z,'rate','log');fig.savefig(root/'test.png');self.assertTrue((root/'test.png').is_file())
            # Re-export without any winners: stale top histories must disappear.
            for snap in m.snapshots:snap['events'][:]=0
            m.export(folder);self.assertFalse(p.exists());self.assertTrue((root/'test.png').is_file())
    def test_late_entry_and_exit_records(self):
        events=np.array([[[9,8,7,6,5,0]],[[1,8,7,6,5,9]],[[9,8,7,6,5,0]]],float)
        membership=collect_top_membership([0,1,2],[.5],events,[('all','all','events',np.ones(6))],top_indices)
        self.assertEqual([r[0] for r in membership[5]],[1]);self.assertEqual([r[0] for r in membership[0]],[0,2])
    def test_optional_accepted_steps_do_not_change_solution(self):
        c=config();m=build(c);m.solve();c['solver']['save_accepted_steps']=True;m2=build(c);m2.solve()
        self.assertGreater(len(m2.snapshots),len(m.snapshots));self.assertEqual(len(m2.snapshots),m2.steps+1)
        self.assertTrue(np.all(np.diff([s['time_s'] for s in m2.snapshots])>0));np.testing.assert_array_equal(m.snapshots[-1]['n'],m2.snapshots[-1]['n'])

    def test_failed_secondary_export_keeps_current_core_and_old_maps_separate(self):
        from unittest.mock import patch
        from result_store import FILE_STORE
        from result_plots import build_plots,PlotOptions
        c=config();c['processes']['electron_ionization']=True;m=build(c);m.solve()
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder);m.export(p);old=ResultData(p).meta['run_id']
            def fail(*args):
                self.assertTrue((p/FILE_STORE).is_file())
                self.assertNotEqual(ResultData(p).meta['run_id'],old)
                raise OSError('simulated disk/path failure')
            with patch('result_slices.export_slices',side_effect=fail):q=m.export(p)
            self.assertEqual(q['slice_export_status'],'error');data=ResultData(p)
            self.assertNotEqual(data.meta['run_id'],old)
            self.assertTrue(build_plots(data,PlotOptions(metrics=['components'])))
            self.assertIn('simulated disk/path failure',(p/'Ошибка_разверток.txt').read_text(encoding='utf-8'))
            self.assertEqual(json.loads((p/ROOT_NAME/'manifest.json').read_text(encoding='utf-8'))['run_id'],old)
            q=m.export(p);self.assertEqual(q['slice_export_status'],'saved');self.assertFalse((p/'Ошибка_разверток.txt').exists())
    def test_user_folder_conflict_does_not_break_core(self):
        c=config();m=build(c);m.solve()
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder);(p/ROOT_NAME).mkdir();user=p/ROOT_NAME/'notes.txt';user.write_text('keep')
            q=m.export(p);self.assertEqual(q['slice_export_status'],'error');self.assertEqual(user.read_text(),'keep');self.assertEqual(len(ResultData(p)['time_s']),3)
    def test_disabled_secondary_export_uses_core_only(self):
        c=config();c['diagnostics']={'export_slices':False};m=build(c);m.solve()
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder);q=m.export(p);self.assertEqual(q['slice_export_status'],'disabled');self.assertFalse((p/ROOT_NAME).exists());self.assertEqual(len(ResultData(p)['time_s']),3)

    def test_partial_category_keeps_other_folders_and_restore(self):
        from unittest.mock import patch
        from result_slices import restore_slices,write_slices as actual
        c=config();c['cells']=2;c['processes']['electron_ionization']=True;m=build(c);m.solve()
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder);root=p/ROOT_NAME
            def fail_one(path,*args,**kwargs):
                if path.name=='температура_средняя':raise OSError('simulated one-category failure')
                return actual(path,*args,**kwargs)
            with patch('result_slices.write_slices',side_effect=fail_one):q=m.export(p)
            self.assertEqual(q['slice_export_status'],'error');self.assertTrue((root/'концентрации_уровней'/TIME).is_dir());self.assertTrue((root/'температура_продольная'/SPACE).is_dir());self.assertTrue((root/'топ5_реакций'/'index.csv').is_file())
            manifest,missing=restore_slices(p);self.assertEqual(manifest['errors'],[]);self.assertEqual(missing,[]);self.assertTrue((root/'температура_средняя'/SPACE).is_dir());self.assertFalse((p/'Ошибка_разверток.txt').exists())
            data=ResultData(p);cat=next(r for r in manifest['categories'] if r['path']=='скорости_реакций');self.assertIn('→',cat['columns'][0]);_,_,v=load_map(root,cat,0);np.testing.assert_array_equal(v,data['reaction_rates'][:,:,0])
    def test_windows_safe_reaction_folder_names(self):
        from pathlib import PureWindowsPath
        for k,r in enumerate([{'reaction':'H I 2²P + e⁻ → H I 1²S + e⁻'}, {'reaction':'A: B / C | D < E > F ? * " \\ '+('X'*180)}]):
            name=reaction_folder(k,r);self.assertLess(len(name),120);self.assertFalse(any(c in name for c in '<>:"/\\|?*'));self.assertFalse(PureWindowsPath(name).is_reserved());self.assertTrue(name.endswith(f'{k+1:06d}'))
