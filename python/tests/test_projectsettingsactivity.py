from __future__ import annotations

import os
import sys
import tempfile
import time
import json
import types
from pathlib import Path
import unittest
from unittest.mock import patch

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

ROOT = Path(__file__).resolve().parents[2]
PYTHON_DIR = ROOT / "python"
if str(PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(PYTHON_DIR))

from test_support_rxgaming_core import ensure_rxgaming_core_test_module

ensure_rxgaming_core_test_module()

if "gaming_ui" not in sys.modules:
    gaming_ui_stub = types.ModuleType("gaming_ui")

    class StubGamingTabs:
        def __init__(self, *args: object, **kwargs: object) -> None:
            del args, kwargs

    gaming_ui_stub.GamingTabs = StubGamingTabs
    sys.modules["gaming_ui"] = gaming_ui_stub

try:
    from PySide6.QtWidgets import QApplication  # type: ignore
    import PySide6.QtWidgets as qt_widgets  # type: ignore
except ModuleNotFoundError:
    QApplication = None
    qt_widgets = None

if QApplication is not None:
    import activity as activity_module  # noqa: E402
    import gamingactivity as gamingactivity_module  # noqa: E402
    import projectsettingsactivity as projectsettingsactivity_module  # noqa: E402
    from activity import WindowMode  # noqa: E402


@unittest.skipIf(QApplication is None, "PySide6 is not available in the test runtime")
class TestProjectSettingsActivity(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.app = QApplication.instance() or QApplication([])
        activity_module.Activity.test = True

    @classmethod
    def tearDownClass(cls) -> None:
        if hasattr(activity_module.Activity, "test"):
            delattr(activity_module.Activity, "test")

    def setUp(self) -> None:
        self.original_project_settings = projectsettingsactivity_module.ProjectSettings
        self.original_project_area = projectsettingsactivity_module.ProjectArea
        self.original_start_project_area_build = projectsettingsactivity_module.start_project_area_build
        self.original_poll_project_area_build = projectsettingsactivity_module.poll_project_area_build
        self.original_finish_project_area_build = projectsettingsactivity_module.finish_project_area_build
        self.original_inspect_lidar_source = projectsettingsactivity_module.inspect_lidar_source
        self.cancel_build = self.enterContext(patch.object(projectsettingsactivity_module, "cancel_project_area_build"))
        self.validate_raw_folder = self.enterContext(patch.object(projectsettingsactivity_module, "validate_raw_lidar_project_folder"))
        projectsettingsactivity_module.inspect_lidar_source = lambda path, check=False: (
            ("processed", "") if Path(path).is_dir() else ("", "")
        )
        self.original_start_activity = activity_module.Activity.start_activity
        self.original_notify_exception = projectsettingsactivity_module.ProjectSettingsActivity.notify_exception
        self.original_notify_save_success = projectsettingsactivity_module.ProjectSettingsActivity.notify_save_success
        self.original_get_save_file_name = qt_widgets.QFileDialog.getSaveFileName
        projectsettingsactivity_module.ProjectSettingsActivity.notify_save_success = staticmethod(lambda text: None)

    def tearDown(self) -> None:
        projectsettingsactivity_module.ProjectSettings = self.original_project_settings
        projectsettingsactivity_module.ProjectArea = self.original_project_area
        projectsettingsactivity_module.start_project_area_build = self.original_start_project_area_build
        projectsettingsactivity_module.poll_project_area_build = self.original_poll_project_area_build
        projectsettingsactivity_module.finish_project_area_build = self.original_finish_project_area_build
        projectsettingsactivity_module.inspect_lidar_source = self.original_inspect_lidar_source
        activity_module.Activity.start_activity = self.original_start_activity
        projectsettingsactivity_module.ProjectSettingsActivity.notify_exception = self.original_notify_exception
        projectsettingsactivity_module.ProjectSettingsActivity.notify_save_success = self.original_notify_save_success
        qt_widgets.QFileDialog.getSaveFileName = self.original_get_save_file_name

    class FakeBuildSnapshot:
        def __init__(
            self,
            *,
            stage: str = "",
            message: str = "",
            completed: int = -1,
            total: int = -1,
            status: str = "running",
            error: str = "",
        ) -> None:
            self.stage = stage
            self.message = message
            self.completed = completed
            self.total = total
            self.status = status
            self.error = error

    class FakeBuildHandle:
        def __init__(
            self,
            snapshots: list["TestProjectSettingsActivity.FakeBuildSnapshot"],
            *,
            result: object | None = None,
            finish_error: Exception | None = None,
        ) -> None:
            self.snapshots = snapshots
            self.result = result
            self.finish_error = finish_error
            self.poll_calls = 0
            self.finish_calls = 0
            self.finalized = False

    def _install_fake_build_api(self, handles: list["TestProjectSettingsActivity.FakeBuildHandle"]) -> list[object]:
        created_handles: list[TestProjectSettingsActivity.FakeBuildHandle] = []

        def fake_start(project_settings: object) -> TestProjectSettingsActivity.FakeBuildHandle:
            del project_settings
            if not handles:
                self.fail("No fake build handles were configured.")
            handle = handles.pop(0)
            created_handles.append(handle)
            return handle

        def fake_poll(handle: TestProjectSettingsActivity.FakeBuildHandle) -> TestProjectSettingsActivity.FakeBuildSnapshot:
            index = min(handle.poll_calls, len(handle.snapshots) - 1)
            handle.poll_calls += 1
            return handle.snapshots[index]

        def fake_finish(handle: TestProjectSettingsActivity.FakeBuildHandle) -> object:
            handle.finish_calls += 1
            if not handle.snapshots:
                raise RuntimeError("No snapshots were configured.")
            terminal = handle.snapshots[min(max(handle.poll_calls - 1, 0), len(handle.snapshots) - 1)]
            if terminal.status == "running":
                raise RuntimeError("Project build is still running.")
            if handle.finalized:
                raise RuntimeError("Project build has already been finalized.")
            handle.finalized = True
            if handle.finish_error is not None:
                raise handle.finish_error
            return handle.result

        projectsettingsactivity_module.start_project_area_build = fake_start
        projectsettingsactivity_module.poll_project_area_build = fake_poll
        projectsettingsactivity_module.finish_project_area_build = fake_finish
        return created_handles

    def test_polling_updates_text_box_before_build_finishes(self) -> None:
        class FakeProjectSettings:
            def __init__(self, *args: object) -> None:
                self.args = args

        class FakeProjectArea:
            pass

        projectsettingsactivity_module.ProjectSettings = FakeProjectSettings
        projectsettingsactivity_module.ProjectArea = FakeProjectArea
        self._install_fake_build_api(
            [
                self.FakeBuildHandle(
                    [
                        self.FakeBuildSnapshot(message="step 1", status="running"),
                        self.FakeBuildSnapshot(message="step 2", status="running"),
                        self.FakeBuildSnapshot(message="finished", status="succeeded"),
                    ],
                    result=FakeProjectArea(),
                )
            ]
        )

        launched = []
        activity_module.Activity.start_activity = staticmethod(lambda *args, **kwargs: launched.append((args, kwargs)))

        with tempfile.TemporaryDirectory() as tmpdir:
            activity = self._make_activity(Path(tmpdir))
            started_at = time.monotonic()
            activity.start_clicked()

            self.assertFalse(activity.start_button.isEnabled())
            self._wait_until(lambda: "step 1" in activity.text_output.toPlainText())
            seen_step_one_at = time.monotonic()

            self.assertIn("Processing started:", activity.text_output.toPlainText())
            self.assertIn("step 1", activity.text_output.toPlainText())
            self.assertLess(seen_step_one_at - started_at, 0.5)
            self.assertNotIn("step 2", activity.text_output.toPlainText())

            self._wait_until(lambda: bool(launched))
            self.assertTrue(activity.start_button.isEnabled())
            self.assertIn("step 2", activity.text_output.toPlainText())

    def test_duplicate_snapshots_do_not_append_duplicate_lines(self) -> None:
        class FakeProjectArea:
            pass

        projectsettingsactivity_module.ProjectArea = FakeProjectArea
        self._install_fake_build_api(
            [
                self.FakeBuildHandle(
                    [
                        self.FakeBuildSnapshot(message="Loading lidar", status="running"),
                        self.FakeBuildSnapshot(message="Loading lidar", status="running"),
                        self.FakeBuildSnapshot(message="finished", status="succeeded"),
                    ],
                    result=FakeProjectArea(),
                )
            ]
        )

        launched = []
        activity_module.Activity.start_activity = staticmethod(lambda *args, **kwargs: launched.append((args, kwargs)))

        with tempfile.TemporaryDirectory() as tmpdir:
            activity = self._make_activity(Path(tmpdir))
            activity.start_clicked()
            self._wait_until(lambda: bool(launched))
            self.assertEqual(1, activity.text_output.toPlainText().count("Loading lidar"))

    def test_advancing_completed_with_same_message_updates_visible_progress(self) -> None:
        class FakeProjectArea:
            pass

        projectsettingsactivity_module.ProjectArea = FakeProjectArea
        self._install_fake_build_api(
            [
                self.FakeBuildHandle(
                    [
                        self.FakeBuildSnapshot(message="Processing units", completed=0, total=10, status="running"),
                        self.FakeBuildSnapshot(message="Processing units", completed=5, total=10, status="running"),
                        self.FakeBuildSnapshot(message="Finished building", completed=10, total=10, status="succeeded"),
                    ],
                    result=FakeProjectArea(),
                )
            ]
        )

        launched = []
        activity_module.Activity.start_activity = staticmethod(lambda *args, **kwargs: launched.append((args, kwargs)))

        with tempfile.TemporaryDirectory() as tmpdir:
            activity = self._make_activity(Path(tmpdir))
            activity.start_clicked()
            self._wait_until(lambda: "[5/10]" in activity.text_output.toPlainText())
            self._wait_until(lambda: bool(launched))
            self.assertIn("Processing units [0/10]", activity.text_output.toPlainText())
            self.assertIn("Processing units [5/10]", activity.text_output.toPlainText())

    def test_success_launches_gaming_activity_with_project_objects(self) -> None:
        class FakeProjectSettings:
            def __init__(self, *args: object) -> None:
                self.args = args

        class FakeProjectArea:
            pass

        projectsettingsactivity_module.ProjectSettings = FakeProjectSettings
        projectsettingsactivity_module.ProjectArea = FakeProjectArea
        self._install_fake_build_api(
            [
                self.FakeBuildHandle(
                    [self.FakeBuildSnapshot(message="finished", status="succeeded")],
                    result=FakeProjectArea(),
                )
            ]
        )

        launched = []
        activity_module.Activity.start_activity = staticmethod(lambda *args, **kwargs: launched.append((args, kwargs)))

        with tempfile.TemporaryDirectory() as tmpdir:
            activity = self._make_activity(Path(tmpdir))
            activity.start_clicked()
            self._wait_until(lambda: len(launched) == 1)

            args, kwargs = launched[0]
            self.assertIs(args[0], projectsettingsactivity_module.GamingActivity)
            self.assertIsNone(args[1])
            self.assertIsInstance(args[2]["ProjectSettings"], FakeProjectSettings)
            self.assertIsInstance(args[2]["ProjectArea"], FakeProjectArea)
            self.assertIsNone(args[2]["ProjectSnapshotPath"])
            self.assertEqual({}, args[2]["SessionState"])
            self.assertEqual("Test Project", args[2]["ProjectSettingsForm"]["project_name"])
            self.assertIs(args[3], projectsettingsactivity_module.WindowMode.Sibling)
            self.assertEqual({}, kwargs)
            self.assertTrue(activity.start_button.isEnabled())

    def test_failure_reenables_start_and_reports_error(self) -> None:
        class FakeProjectSettings:
            def __init__(self, *args: object) -> None:
                self.args = args

        projectsettingsactivity_module.ProjectSettings = FakeProjectSettings
        self._install_fake_build_api(
            [
                self.FakeBuildHandle(
                    [
                        self.FakeBuildSnapshot(message="before error", status="running"),
                        self.FakeBuildSnapshot(message="before error", status="failed", error="boom"),
                    ],
                    finish_error=RuntimeError("boom"),
                )
            ]
        )

        launched = []
        activity_module.Activity.start_activity = staticmethod(lambda *args, **kwargs: launched.append((args, kwargs)))
        errors = []
        projectsettingsactivity_module.ProjectSettingsActivity.notify_exception = staticmethod(errors.append)

        with tempfile.TemporaryDirectory() as tmpdir:
            activity = self._make_activity(Path(tmpdir))
            activity.start_clicked()

            self._wait_until(lambda: bool(errors))

            self.assertEqual([], launched)
            self.assertTrue(activity.start_button.isEnabled())
            self.assertIn("before error", activity.text_output.toPlainText())
            self.assertIn("boom", errors[0])
            self.assertIn("Debugging Traceback", errors[0])

    def test_closing_window_stops_polling_and_disposes_handle(self) -> None:
        handle = self.FakeBuildHandle(
            [
                self.FakeBuildSnapshot(message="step 1", status="running"),
                self.FakeBuildSnapshot(message="step 1", status="running"),
            ]
        )
        self._install_fake_build_api([handle])

        with tempfile.TemporaryDirectory() as tmpdir:
            activity = self._make_activity(Path(tmpdir))
            activity.start_clicked()
            self._wait_until(lambda: handle.poll_calls > 0)
            worker = activity.worker
            self.assertIsNotNone(worker)
            activity.window.close()
            self.app.processEvents()
            self.assertFalse(activity._progress_timer.isActive())
            self.assertIsNone(activity.worker)
            assert worker is not None
            self.assertIsNone(worker.handle)
            self.cancel_build.assert_called_once_with(handle)

    def test_finalize_raises_while_build_is_running(self) -> None:
        worker = projectsettingsactivity_module.ProjectBuildWorker(
            "project",
            "unit",
            "ref",
            "prop",
            "fia",
            "lidar",
            "name",
            "save",
            4,
        )
        self._install_fake_build_api(
            [self.FakeBuildHandle([self.FakeBuildSnapshot(message="running", status="running")])]
        )

        worker.start()

        with self.assertRaisesRegex(RuntimeError, "still running"):
            worker.finalize()

    def test_finalize_rejects_double_finish(self) -> None:
        class FakeProjectArea:
            pass

        worker = projectsettingsactivity_module.ProjectBuildWorker(
            "project",
            "unit",
            "ref",
            "prop",
            "fia",
            "lidar",
            "name",
            "save",
            4,
        )
        self._install_fake_build_api(
            [
                self.FakeBuildHandle(
                    [self.FakeBuildSnapshot(message="done", status="succeeded")],
                    result=FakeProjectArea(),
                )
            ]
        )

        worker.start()
        self.assertIsInstance(worker.finalize(), FakeProjectArea)
        with self.assertRaisesRegex(RuntimeError, "already been finalized"):
            worker.finalize()

    def test_save_settings_as_preserves_descriptive_filename(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            activity = self._make_activity(Path(tmpdir))
            save_path = Path(tmpdir) / "demo-template.json"
            qt_widgets.QFileDialog.getSaveFileName = staticmethod(
                lambda *args, **kwargs: (str(save_path), "RxGaming settings files (*.json)")
            )

            activity.save_as_clicked()

            self.assertEqual(str(save_path), activity.save_file_location)
            payload = json.loads(save_path.read_text(encoding="utf-8"))
            self.assertEqual("rxgaming-settings", payload["format"])
            self.assertEqual("Test Project", payload["form_state"]["project_name"])

    def test_autosave_accepts_new_project_folder_when_parent_exists(self) -> None:
        class FakeProjectSettings:
            def __init__(self, *args: object) -> None:
                self.args = args

        class FakeProjectArea:
            pass

        projectsettingsactivity_module.ProjectSettings = FakeProjectSettings
        projectsettingsactivity_module.ProjectArea = FakeProjectArea
        self._install_fake_build_api(
            [
                self.FakeBuildHandle(
                    [self.FakeBuildSnapshot(message="finished", status="succeeded")],
                    result=FakeProjectArea(),
                )
            ]
        )

        launched = []
        activity_module.Activity.start_activity = staticmethod(lambda *args, **kwargs: launched.append((args, kwargs)))

        with tempfile.TemporaryDirectory() as tmpdir:
            activity = self._make_activity(Path(tmpdir))
            target_folder = Path(tmpdir) / "new-project-folder"
            activity.auto_save_checkbox.setChecked(True)
            activity.auto_save_line_edit.set_text(str(target_folder))
            with patch.object(
                qt_widgets.QMessageBox, "question", return_value=qt_widgets.QMessageBox.StandardButton.No
            ) as question:
                activity.start_clicked()
                self._wait_until(lambda: len(launched) == 1)
                question.assert_not_called()

            args, _kwargs = launched[0]
            self.assertEqual(str(target_folder), args[2]["ProjectSnapshotPath"])

    def test_autosave_confirms_overwrite_for_project_or_settings_only(self) -> None:
        class FakeProjectArea:
            pass

        projectsettingsactivity_module.ProjectArea = FakeProjectArea
        buttons = qt_widgets.QMessageBox.StandardButton
        for filename in ("project.json", "settings.json"):
            with self.subTest(filename=filename), tempfile.TemporaryDirectory() as tmpdir:
                created_handles = self._install_fake_build_api(
                    [
                        self.FakeBuildHandle(
                            [self.FakeBuildSnapshot(message="finished", status="succeeded")],
                            result=FakeProjectArea(),
                        )
                    ]
                )
                activity = self._make_activity(Path(tmpdir))
                self.addCleanup(activity.window.close)
                target_folder = Path(tmpdir) / "existing-save"
                target_folder.mkdir()
                existing_path = target_folder / filename
                existing_path.write_text("{}", encoding="utf-8")
                activity.auto_save_checkbox.setChecked(True)
                activity.auto_save_line_edit.set_text(str(target_folder))

                with (
                    patch.object(qt_widgets.QMessageBox, "question", side_effect=[buttons.No, buttons.Yes]) as question,
                    patch.object(activity_module.Activity, "start_activity") as launch,
                ):
                    activity.start_clicked()

                    question.assert_called_once()
                    self.assertIn(str(target_folder), question.call_args.args[2])
                    self.assertEqual(buttons.No, question.call_args.args[-1])
                    self.assertEqual([], created_handles)
                    self.assertEqual("{}", existing_path.read_text(encoding="utf-8"))
                    self.assertTrue(activity.start_button.isEnabled())
                    launch.assert_not_called()

                    activity.start_clicked()
                    activity.auto_save_line_edit.set_text(str(Path(tmpdir) / "different-folder"))
                    self._wait_until(lambda: launch.called)

                    self.assertEqual(2, question.call_count)
                    launch.assert_called_once()
                    saved_state = launch.call_args.args[2]
                    self.assertEqual(str(target_folder), saved_state["ProjectSnapshotPath"])
                    self.assertEqual(str(target_folder), saved_state["ProjectSettingsForm"]["auto_save_path"])

    def test_autosave_rejects_missing_parent_folder(self) -> None:
        errors = []
        projectsettingsactivity_module.ProjectSettingsActivity.notify_exception = staticmethod(errors.append)

        with tempfile.TemporaryDirectory() as tmpdir:
            activity = self._make_activity(Path(tmpdir))
            missing_parent = Path(tmpdir) / "missing-parent" / "project-folder"
            activity.auto_save_checkbox.setChecked(True)
            activity.auto_save_line_edit.set_text(str(missing_parent))

            activity.start_clicked()

            self.assertEqual(
                ["The parent folder for the project folder does not exist. Enter a valid folder path before continuing."],
                errors,
            )

    def test_optional_rows_follow_the_lidar_source_selected_by_file_or_folder(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            activity = self._make_activity(root)
            cloud = root / "canopy.LAZ"
            tiles = root / "tiles"
            processed = root / "lidar"
            cloud.touch()
            tiles.mkdir()
            with patch.object(projectsettingsactivity_module, "inspect_lidar_source", side_effect=lambda path, check=False: (
                ("raw", "") if Path(path) in (cloud, tiles) else ("processed", "")
            )):
                with patch.object(qt_widgets.QFileDialog, "getOpenFileName", return_value=(str(cloud), "")):
                    activity.lidar_data_path_edit.button.menu().actions()[0].trigger()
                activity._refresh_lidar_source()
                self.assertEqual(str(cloud), activity.lidar_data_path_edit.text())
                self.assertFalse(activity.lidar_vertical_units_edit.isHidden())
                self.assertFalse(activity.lidar_dem_path_edit.isHidden())
                self.assertFalse(activity.auto_save_checkbox.isVisible())
                self.assertTrue(activity.auto_save_line_edit.isEnabled())

                for folder in (tiles, processed):
                    with patch.object(qt_widgets.QFileDialog, "getExistingDirectory", return_value=str(folder)):
                        activity.lidar_data_path_edit.button.menu().actions()[1].trigger()
                    activity._refresh_lidar_source()
                    self.assertEqual(str(folder), activity.lidar_data_path_edit.text())
                    self.assertEqual(folder == processed, activity.lidar_dem_path_edit.isHidden())
                    self.assertEqual(folder == processed, activity.auto_save_checkbox.isVisible())
                    self.assertEqual(folder == tiles, activity.auto_save_line_edit.isEnabled())
            activity.window.close()

    def test_raw_lidar_auto_prompts_only_for_missing_vertical_units(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            activity = self._make_activity(root)
            cloud = root / "canopy.las"
            cloud.touch()
            activity.lidar_data_path_edit.set_text(str(cloud))
            project_folder = root / "new-project"
            activity.auto_save_line_edit.set_text(str(project_folder))
            with (
                patch.object(projectsettingsactivity_module, "inspect_lidar_source", side_effect=lambda path, check=False: (
                    "raw", path if check else ""
                )),
                patch.object(qt_widgets.QInputDialog, "getItem", side_effect=[("", False), ("US survey feet", True)]) as prompt,
                patch.object(projectsettingsactivity_module, "start_project_area_build") as build,
            ):
                activity.start_clicked()
                build.assert_not_called()
                activity.start_clicked()
                settings = build.call_args.args[0]
                self.assertEqual("us-ft", settings.lidarVerticalUnits)
                self.assertEqual("", settings.lidarDemPath)
                self.assertEqual(str(project_folder.resolve()), settings.savePath)
                self.assertEqual(2, prompt.call_count)
                self.assertEqual("us-ft", activity.save()["ProjectSettingsForm"]["lidar_vertical_units"])
            activity.window.close()

    def test_raw_lidar_rejects_missing_dem_path(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            activity = self._make_activity(root)
            cloud = root / "canopy.las"
            cloud.touch()
            activity.lidar_data_path_edit.set_text(str(cloud))
            activity.auto_save_line_edit.set_text(str(root / "new-project"))
            activity.lidar_dem_path_edit.set_text(str(root / "missing.tif"))
            with (
                patch.object(projectsettingsactivity_module, "inspect_lidar_source", return_value=("raw", "")),
                patch.object(activity, "notify_exception") as notify,
                patch.object(projectsettingsactivity_module, "start_project_area_build") as build,
            ):
                activity.start_clicked()
                notify.assert_called_once_with("The ground DEM must be an existing raster file.")
                build.assert_not_called()
            activity.window.close()

    def test_legacy_raw_settings_require_a_project_folder_at_start(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            activity = self._make_activity(root)
            cloud = root / "canopy.las"
            cloud.touch()
            legacy_form = activity._collect_form_state()
            legacy_form.pop("auto_save_enabled")
            legacy_form.pop("auto_save_path")
            legacy_form["lidar_data_path"] = str(cloud)
            with (
                patch.object(projectsettingsactivity_module, "inspect_lidar_source", return_value=("raw", "")),
                patch.object(activity, "notify_exception") as notify,
                patch.object(projectsettingsactivity_module, "start_project_area_build") as build,
            ):
                activity._apply_form_state(legacy_form)
                self.assertTrue(activity.auto_save_line_edit.isEnabled())
                activity.start_clicked()
                notify.assert_called_once_with("Choose an Auto-Save project folder for raw LAS/LAZ imports.")
                build.assert_not_called()
            activity.window.close()

    def test_raw_project_folder_volume_error_prevents_build(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            activity = self._make_activity(root)
            cloud = root / "canopy.las"
            cloud.touch()
            activity.lidar_data_path_edit.set_text(str(cloud))
            project_folder = root / "project"
            activity.auto_save_line_edit.set_text(str(project_folder))
            self.validate_raw_folder.side_effect = RuntimeError("Choose a folder outside the system volume.")
            with (
                patch.object(projectsettingsactivity_module, "inspect_lidar_source", return_value=("raw", "")),
                patch.object(activity, "notify_exception") as notify,
                patch.object(projectsettingsactivity_module, "start_project_area_build") as build,
            ):
                activity.start_clicked()
                self.validate_raw_folder.assert_called_once_with(str(project_folder))
                notify.assert_called_once_with("Choose a folder outside the system volume.")
                build.assert_not_called()
            activity.window.close()

    def test_processed_lidar_can_start_without_auto_save(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            activity = self._make_activity(Path(tmpdir))
            with patch.object(projectsettingsactivity_module, "start_project_area_build") as build:
                activity.start_clicked()
                self.assertEqual("", build.call_args.args[0].savePath)
                self.validate_raw_folder.assert_not_called()
            activity.window.close()

    def test_successful_raw_import_writes_initial_snapshot(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            activity = self._make_activity(root)
            cloud = root / "canopy.las"
            cloud.touch()
            activity.lidar_data_path_edit.set_text(str(cloud))
            target = root / "project"
            activity.auto_save_line_edit.set_text(str(target))

            class FakeProjectArea:
                rxUnits = []

            projectsettingsactivity_module.ProjectArea = FakeProjectArea
            self._install_fake_build_api([
                self.FakeBuildHandle(
                    [self.FakeBuildSnapshot(status="succeeded")],
                    result=FakeProjectArea(),
                ),
            ])
            with (
                patch.object(projectsettingsactivity_module, "inspect_lidar_source", return_value=("raw", "")),
                patch.object(projectsettingsactivity_module, "write_project_snapshot") as write,
                patch.object(activity_module.Activity, "start_activity") as launch,
            ):
                activity.start_clicked()
                self._wait_until(lambda: launch.called)
                write.assert_called_once()
                self.assertEqual(str(target.resolve()), write.call_args.args[0])
                self.assertEqual(str(cloud), write.call_args.kwargs["form_state"]["lidar_data_path"])
                self.assertEqual(str(target.resolve()), launch.call_args.args[2]["ProjectSnapshotPath"])
            activity.window.close()

    def _make_activity(self, tmpdir: Path) -> projectsettingsactivity_module.ProjectSettingsActivity:
        unit_path = tmpdir / "units.shp"
        unit_path.write_text("", encoding="utf-8")
        lidar_path = tmpdir / "lidar"
        lidar_path.mkdir()

        activity = projectsettingsactivity_module.ProjectSettingsActivity(
            None,
            projectsettingsactivity_module.WindowMode.SimultaneousParent,
        )
        activity.on_start({}, prop_table_path="props.csv", fia_path="fia.csv")
        activity.prj_name_edit.setText("Test Project")
        activity.unit_poly_path_edit.set_text(str(unit_path))
        activity.lidar_data_path_edit.set_text(str(lidar_path))
        activity.reference_data_path_edit.set_text("")
        activity.unit_name_edit.setText("UnitName")
        activity.threads_edit.setValue(2)
        activity.window.show()
        self.app.processEvents()
        return activity

    def _wait_until(self, predicate: object, timeout: float = 2.0) -> None:
        deadline = time.monotonic() + timeout
        while time.monotonic() < deadline:
            self.app.processEvents()
            if predicate():
                return
            time.sleep(0.01)
        self.fail("Timed out waiting for condition")


if __name__ == "__main__":
    unittest.main()


@unittest.skipIf(QApplication is None, "PySide6 is not available in the test runtime")
@unittest.skipUnless(os.environ.get("RXGAMING_LIDAR_TEST_FOLDER"), "Set a non-system Auto-Save drive for native LiDAR tests.")
class TestNativeLidarScratch(unittest.TestCase):
    def test_chunked_canopy_and_watershed_match_full_unit_on_flat_ground(self) -> None:
        from struct import pack_into, unpack_from

        import numpy as np
        import rxgaming_core as core

        self.assertEqual("rxgaming_core", core.ProjectArea.__module__, "Rebuild and load the native extension first.")
        repo = Path(__file__).resolve().parents[2]
        fixtures = repo / "testdata" / "las-laz"
        resources = repo / "resources"
        core.set_proj_db_path(str(resources))
        source = (fixtures / "two-crowns.las").read_bytes()
        point_offset = unpack_from("<I", source, 96)[0]
        record_size = unpack_from("<H", source, 105)[0]
        point_count = unpack_from("<I", source, 107)[0]

        def duplicate_returns(path: Path, copies: int) -> None:
            header = bytearray(source[:point_offset])
            pack_into("<II", header, 107, point_count * copies, point_count * copies)
            with path.open("wb") as output:
                output.write(header)
                for offset in range(point_offset, len(source), record_size):
                    output.write(source[offset:offset + record_size] * copies)

        with tempfile.TemporaryDirectory(dir=os.environ["RXGAMING_LIDAR_TEST_FOLDER"]) as tmpdir:
            root = Path(tmpdir)

            def import_unit(name: str, copies: int) -> tuple[object, bool]:
                cloud = root / f"{name}.las"
                project = root / name
                duplicate_returns(cloud, copies)
                settings = core.ProjectSettings(
                    name, str(fixtures / "unit.shp"), "", str(resources / "mcs_prop.csv"),
                    str(resources / "fia"), str(cloud), "NAME", str(project), 1,
                )
                handle = core.start_project_area_build(settings)
                used_scratch = False
                deadline = time.monotonic() + 180
                try:
                    while time.monotonic() < deadline:
                        used_scratch |= any(project.glob(".rxgaming-lidar-*"))
                        status = core.poll_project_area_build(handle)
                        if status.status != "running":
                            area = core.finish_project_area_build(handle)
                            self.assertEqual(1, len(area.rxUnits))
                            self.assertFalse(any(project.glob(".rxgaming-lidar-*")))
                            return area.rxUnits[0], used_scratch
                        time.sleep(0.01)
                    self.fail("Timed out waiting for the native LiDAR fixture.")
                finally:
                    core.cancel_project_area_build(handle)

            # The larger fixture crosses the terrain-return limit after clipping.
            full, full_used_scratch = import_unit("full", 11)
            chunked, chunked_used_scratch = import_unit("chunked", 1600)
            self.assertFalse(full_used_scratch)
            self.assertTrue(chunked_used_scratch)
            np.testing.assert_allclose(chunked.get_chm(), full.get_chm(), rtol=0, atol=1e-9, equal_nan=True)
            np.testing.assert_array_equal(chunked.get_basin(), full.get_basin())
            np.testing.assert_allclose(chunked.get_taos(), full.get_taos(), rtol=0, atol=1e-9)

    def _import_canopy_points(self, points: list[tuple[float, float, float, int]]) -> object:
        from runpy import run_path

        import rxgaming_core as core

        self.assertEqual("rxgaming_core", core.ProjectArea.__module__, "Rebuild and load the native extension first.")
        repo = Path(__file__).resolve().parents[2]
        fixtures = repo / "testdata" / "las-laz"
        resources = repo / "resources"
        core.set_proj_db_path(str(resources))

        with tempfile.TemporaryDirectory(dir=os.environ["RXGAMING_LIDAR_TEST_FOLDER"]) as tmpdir:
            root = Path(tmpdir)
            cloud = root / "canopy.las"
            write_las = run_path(str(fixtures / "make_fixtures.py"))["write_las"]
            write_las(cloud, points)
            settings = core.ProjectSettings(
                "Lapis canopy regression", str(fixtures / "unit.shp"), "", str(resources / "mcs_prop.csv"),
                str(resources / "fia"), str(cloud), "NAME", str(root / "project"), 1,
                lidarDemPath=str(fixtures / "ground.asc"),
            )
            area = core.ProjectArea(settings)
            self.assertEqual(1, len(area.rxUnits))
            return area.rxUnits[0]

    def test_lapis_footprint_and_directional_fill_use_original_maxima(self) -> None:
        import numpy as np

        # Each cardinal offset reaches the next cell, but neither diagonal component does.
        unit = self._import_canopy_points([(600_005.10, 5_260_003.35, 112, 5)])
        epsilon = 1e-6
        smoothed = 12 - 2 * epsilon / 3
        filled = 12 - 2 * epsilon / (2 + 1 / np.sqrt(2))
        np.testing.assert_allclose(unit.get_chm(), [[smoothed, filled], [smoothed, smoothed]], rtol=0, atol=1e-10)
        np.testing.assert_array_equal(unit.get_basin(), [[2, 2], [2, 2]])
        np.testing.assert_allclose(unit.get_taos()[:, :2], [[600_004.875, 5_260_003.875]], rtol=0, atol=1e-9)

    def test_lapis_watershed_uses_fifo_within_a_height_bin(self) -> None:
        import numpy as np

        # The right peak and its inner neighbor are slightly higher, but share bins with the left pair.
        heights = [10.01, 8, 2.01, 8, 10.02]
        points = [(600_004.125 + 0.75 * i, 5_260_002.375, 100 + height, 5) for i, height in enumerate(heights)]
        unit = self._import_canopy_points(points)
        np.testing.assert_allclose(unit.get_chm(), [[9.005, 20.02 / 3, 18.01 / 3, 20.03 / 3, 9.01]], rtol=0, atol=1e-9)
        np.testing.assert_array_equal(unit.get_basin(), [[2, 2, 2, 3, 3]])

    def test_exterior_treetop_competes_and_interior_plateau_has_one_seed(self) -> None:
        import numpy as np

        heights = [12, 10, 2, 4, 10, 10, 4, 2]
        points = [(600_000.375 + 0.75 * i, 5_260_002.375, 100 + height, 5) for i, height in enumerate(heights)]
        unit = self._import_canopy_points(points)
        np.testing.assert_allclose(unit.get_chm(), [[8, 16 / 3, 16 / 3, 8, 8, 16 / 3, 3]], rtol=0, atol=1e-9)
        np.testing.assert_array_equal(unit.get_basin(), [[1, 1, 3, 3, 3, 3, 3]])
        np.testing.assert_allclose(unit.get_taos()[:, :4],
            [[600_003.375, 5_260_002.375, 8, np.sqrt(5 * 0.75**2 / np.pi)]], rtol=0, atol=1e-9)


class TestGamingActivity(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.app = QApplication.instance() or QApplication([])
        activity_module.Activity.test = True

    @classmethod
    def tearDownClass(cls) -> None:
        if hasattr(activity_module.Activity, "test"):
            delattr(activity_module.Activity, "test")

    def setUp(self) -> None:
        self.original_project_settings = gamingactivity_module.ProjectSettings
        self.original_project_area = gamingactivity_module.ProjectArea
        self.original_tabs = gamingactivity_module.GamingTabs
        self.original_persistence = gamingactivity_module.ProjectSnapshotSessionPersistence
        self.original_export_georeferenced_raster = gamingactivity_module.export_georeferenced_raster
        self.original_notify_success = gamingactivity_module.GamingActivity._notify_save_success
        self.original_notify_failure = gamingactivity_module.GamingActivity._notify_save_failure
        self.original_question = qt_widgets.QMessageBox.question

    def tearDown(self) -> None:
        gamingactivity_module.ProjectSettings = self.original_project_settings
        gamingactivity_module.ProjectArea = self.original_project_area
        gamingactivity_module.GamingTabs = self.original_tabs
        gamingactivity_module.ProjectSnapshotSessionPersistence = self.original_persistence
        gamingactivity_module.export_georeferenced_raster = self.original_export_georeferenced_raster
        gamingactivity_module.GamingActivity._notify_save_success = self.original_notify_success
        gamingactivity_module.GamingActivity._notify_save_failure = self.original_notify_failure
        qt_widgets.QMessageBox.question = self.original_question
        for widget in self.app.topLevelWidgets():
            widget.close()

    def test_save_project_as_uses_folder_and_followup_save_reuses_it(self) -> None:
        class FakeProjectSettings:
            def __init__(self) -> None:
                self.name = "Demo"
                self.unitPolyPath = "units.shp"
                self.refDataPath = ""
                self.mcsPropPath = "props.csv"
                self.fiaPath = "fia.csv"
                self.lidarPath = "lidar"
                self.unitName = "NAME"
                self.savePath = ""
                self.nThread = 2

        class FakeProjectArea:
            pass

        class FakeSessionState:
            def to_dict(self) -> dict[str, object]:
                return {"active_page": 1}

        class FakeTabs(projectsettingsactivity_module.QTextBrowser):
            def __init__(self, *args: object, **kwargs: object) -> None:
                super().__init__()
                self.session_state = FakeSessionState()

        save_calls: list[str] = []

        class FakePersistence:
            def __init__(self, project_root: str, **kwargs: object) -> None:
                self.project_root = project_root

            def initialize_snapshot(self, state: object) -> None:
                del state

            def save_full_project(self, state: object) -> Path:
                del state
                save_calls.append(self.project_root)
                return Path(self.project_root)

        gamingactivity_module.ProjectSettings = FakeProjectSettings
        gamingactivity_module.ProjectArea = FakeProjectArea
        gamingactivity_module.GamingTabs = FakeTabs
        gamingactivity_module.ProjectSnapshotSessionPersistence = FakePersistence
        gamingactivity_module.GamingActivity._notify_save_success = staticmethod(lambda text: None)
        gamingactivity_module.GamingActivity._notify_save_failure = staticmethod(lambda text: self.fail(text))

        with tempfile.TemporaryDirectory() as tmpdir:
            project_root = Path(tmpdir) / "saved-project"

            import PySide6.QtWidgets as qt_widgets

            original_get_existing_directory = qt_widgets.QFileDialog.getExistingDirectory
            qt_widgets.QFileDialog.getExistingDirectory = staticmethod(lambda *args, **kwargs: str(project_root))
            try:
                activity = gamingactivity_module.GamingActivity(None, WindowMode.SimultaneousParent)
                activity.on_start(
                    {
                        "ProjectSettings": FakeProjectSettings(),
                        "ProjectArea": FakeProjectArea(),
                        "ProjectSettingsForm": {"project_name": "Demo"},
                        "SessionState": {},
                    }
                )

                activity.save_project_as()
                activity.save_project()

                self.assertEqual([str(project_root), str(project_root)], save_calls)
                self.assertEqual(str(project_root), activity.project_snapshot_path)
            finally:
                qt_widgets.QFileDialog.getExistingDirectory = original_get_existing_directory

    def test_save_project_as_warns_before_overwriting_existing_project_folder(self) -> None:
        class FakeProjectSettings:
            def __init__(self) -> None:
                self.name = "Demo"
                self.unitPolyPath = "units.shp"
                self.refDataPath = ""
                self.mcsPropPath = "props.csv"
                self.fiaPath = "fia.csv"
                self.lidarPath = "lidar"
                self.unitName = "NAME"
                self.savePath = ""
                self.nThread = 2

        class FakeProjectArea:
            pass

        class FakeSessionState:
            def to_dict(self) -> dict[str, object]:
                return {"active_page": 1}

        class FakeTabs(projectsettingsactivity_module.QTextBrowser):
            def __init__(self, *args: object, **kwargs: object) -> None:
                super().__init__()
                self.session_state = FakeSessionState()

        save_calls: list[str] = []
        question_calls: list[str] = []

        class FakePersistence:
            def __init__(self, project_root: str, **kwargs: object) -> None:
                self.project_root = project_root

            def initialize_snapshot(self, state: object) -> None:
                del state

            def save_full_project(self, state: object) -> Path:
                del state
                save_calls.append(self.project_root)
                return Path(self.project_root)

        gamingactivity_module.ProjectSettings = FakeProjectSettings
        gamingactivity_module.ProjectArea = FakeProjectArea
        gamingactivity_module.GamingTabs = FakeTabs
        gamingactivity_module.ProjectSnapshotSessionPersistence = FakePersistence
        gamingactivity_module.GamingActivity._notify_save_success = staticmethod(lambda text: None)
        gamingactivity_module.GamingActivity._notify_save_failure = staticmethod(lambda text: self.fail(text))

        with tempfile.TemporaryDirectory() as tmpdir:
            project_root = Path(tmpdir) / "saved-project"
            project_root.mkdir()
            (project_root / "project.json").write_text("{}", encoding="utf-8")

            original_get_existing_directory = qt_widgets.QFileDialog.getExistingDirectory
            qt_widgets.QFileDialog.getExistingDirectory = staticmethod(lambda *args, **kwargs: str(project_root))
            try:
                activity = gamingactivity_module.GamingActivity(None, WindowMode.SimultaneousParent)
                activity.on_start(
                    {
                        "ProjectSettings": FakeProjectSettings(),
                        "ProjectArea": FakeProjectArea(),
                        "ProjectSettingsForm": {"project_name": "Demo"},
                        "SessionState": {},
                    }
                )

                qt_widgets.QMessageBox.question = staticmethod(
                    lambda *args, **kwargs: question_calls.append(str(project_root)) or qt_widgets.QMessageBox.StandardButton.No
                )
                activity.save_project_as()
                self.assertEqual([str(project_root)], question_calls)
                self.assertEqual([], save_calls)

                qt_widgets.QMessageBox.question = staticmethod(
                    lambda *args, **kwargs: qt_widgets.QMessageBox.StandardButton.Yes
                )
                activity.save_project_as()
                self.assertEqual([str(project_root)], save_calls)
            finally:
                qt_widgets.QFileDialog.getExistingDirectory = original_get_existing_directory

    def test_georeferenced_raster_export_action_is_available(self) -> None:
        class FakeProjectSettings:
            def __init__(self) -> None:
                self.name = "Demo"
                self.unitPolyPath = "units.shp"
                self.refDataPath = ""
                self.mcsPropPath = "props.csv"
                self.fiaPath = "fia.csv"
                self.lidarPath = "lidar"
                self.unitName = "NAME"
                self.savePath = ""
                self.nThread = 2

        class FakeProjectArea:
            pass

        class FakeSessionState:
            def to_dict(self) -> dict[str, object]:
                return {}

        class FakeTabs(projectsettingsactivity_module.QTextBrowser):
            def __init__(self, *args: object, **kwargs: object) -> None:
                super().__init__()
                self.session_state = FakeSessionState()

        triggered: list[object] = []

        gamingactivity_module.ProjectSettings = FakeProjectSettings
        gamingactivity_module.ProjectArea = FakeProjectArea
        gamingactivity_module.GamingTabs = FakeTabs
        gamingactivity_module.export_georeferenced_raster = lambda tabs, window: triggered.append((tabs, window))

        activity = gamingactivity_module.GamingActivity(None, WindowMode.SimultaneousParent)
        activity.on_start(
            {
                "ProjectSettings": FakeProjectSettings(),
                "ProjectArea": FakeProjectArea(),
                "ProjectSettingsForm": {"project_name": "Demo"},
                "SessionState": {},
            }
        )

        self.assertEqual('&Export georeferenced raster image ("*.tif")', activity.export_georeferenced_raster_action.text())
        activity.export_georeferenced_raster()
        self.assertEqual(1, len(triggered))
