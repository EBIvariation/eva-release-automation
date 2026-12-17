import gzip
import os
import tempfile
from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import MagicMock, patch

from publish_release_to_ftp.publish_release_files_to_ftp import (
    all_release_data_files_empty,
    copy_current_assembly_data_to_ftp,
    copy_current_unmapped_files,
    hardlink_previous_unmapped_files,
    get_folder_path_for_assembly,
    get_folder_path_for_species,
    get_folder_path_for_species_assembly,
    get_release_file_list_for_assembly,
    hardlink_to_previous_release_assembly_files_in_ftp,
    publish_assembly_release_files_to_ftp,
    publish_release_files_to_ftp,
    publish_release_top_level_files_to_ftp,
    release_top_level_files_to_copy,
    remove_species_folder_if_empty,
)

TAXONOMY = 9606
ASSEMBLY_ACCESSION = 'GCA_000001405.15'
SPECIES_FOLDER = 'homo_sapiens'
RELEASE_VERSION = 5


def make_assembly_info(should_be_released=True, num_rs_to_release=10):
    return {
        'taxonomy': TAXONOMY,
        'assembly_accession': ASSEMBLY_ACCESSION,
        'release_version': RELEASE_VERSION,
        'release_folder_name': SPECIES_FOLDER,
        'should_be_released': should_be_released,
        'num_rs_to_release': num_rs_to_release,
    }


def write_release_file(file_path, content):
    if file_path.endswith('.gz'):
        with gzip.open(file_path, 'wt') as f:
            f.write(content)
    else:
        with open(file_path, 'w') as f:
            f.write(content)


def make_release_properties(tmp_dir, release_version=RELEASE_VERSION):
    ftp_base = os.path.join(tmp_dir, 'ftp')
    return SimpleNamespace(
        release_version=release_version,
        staging_release_folder=os.path.join(tmp_dir, 'staging'),
        public_ftp_release_base_folder=ftp_base,
        public_ftp_current_release_folder=os.path.join(ftp_base, f'release_{release_version}'),
        public_ftp_previous_release_folder=os.path.join(ftp_base, f'release_{release_version - 1}'),
    )


class TestPublishReleaseFilesToFTP(TestCase):

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = self._tmp.name
        self.release_properties = make_release_properties(self.tmp)
        self.assembly_info = make_assembly_info()

    def tearDown(self):
        self._tmp.cleanup()

    # ------------------------------------------------------------------
    # Helpers
    # ------------------------------------------------------------------

    def _create_previous_assembly_folder(self):
        """Create previous-release assembly folder with all expected files."""
        prev_folder = get_folder_path_for_species_assembly(
            self.release_properties.public_ftp_previous_release_folder, SPECIES_FOLDER, ASSEMBLY_ACCESSION)
        os.makedirs(prev_folder, exist_ok=True)
        for filename in get_release_file_list_for_assembly(self.assembly_info) + ['md5checksums.txt']:
            write_release_file(os.path.join(prev_folder, filename), 'Previous release')
        return prev_folder

    def _create_staging_assembly_folder(self, content='New release'):
        """Create staging folder with all expected files for an assembly."""
        staging = os.path.join(
            self.release_properties.staging_release_folder, SPECIES_FOLDER, ASSEMBLY_ACCESSION)
        os.makedirs(staging, exist_ok=True)
        for filename in get_release_file_list_for_assembly(self.assembly_info):
            write_release_file(os.path.join(staging, filename), content)
        return staging

    # ------------------------------------------------------------------
    # publish_release_top_level_files_to_ftp
    # ------------------------------------------------------------------

    def test_publish_release_top_level_files_to_ftp(self):
        dest_dir = self.release_properties.public_ftp_current_release_folder
        os.makedirs(dest_dir)

        publish_release_top_level_files_to_ftp(self.release_properties)

        for filename in release_top_level_files_to_copy:
            self.assertTrue(os.path.exists(os.path.join(dest_dir, filename)),
                            f"Expected {filename} in FTP release folder")

    # ------------------------------------------------------------------
    # hardlink_to_previous_release_assembly_files_in_ftp
    # ------------------------------------------------------------------

    def test_hardlink_to_previous_release_assembly_files_in_ftp(self):
        prev_folder = self._create_previous_assembly_folder()

        hardlink_to_previous_release_assembly_files_in_ftp(self.assembly_info, SPECIES_FOLDER, self.release_properties)

        curr_folder = get_folder_path_for_species_assembly(
            self.release_properties.public_ftp_current_release_folder, SPECIES_FOLDER, ASSEMBLY_ACCESSION)
        self.assertTrue(os.path.isdir(curr_folder))
        for filename in get_release_file_list_for_assembly(self.assembly_info) + ['md5checksums.txt']:
            curr_file = os.path.join(curr_folder, filename)
            prev_file = os.path.join(prev_folder, filename)
            self.assertTrue(os.path.exists(curr_file), f"Expected {filename} to be hard-linked")
            self.assertEqual(os.stat(curr_file).st_ino, os.stat(prev_file).st_ino,
                             f"{filename} should share inode with previous release copy")

    def test_hardlink_logs_when_previous_release_missing(self):
        with self.assertLogs('publish_release_to_ftp.publish_release_files_to_ftp', level='ERROR') as ctx:
            hardlink_to_previous_release_assembly_files_in_ftp(
                self.assembly_info, SPECIES_FOLDER, self.release_properties)

        self.assertIn('does not exist', ctx.output[0])

    # ------------------------------------------------------------------
    # copy_current_assembly_data_to_ftp
    # ------------------------------------------------------------------

    def test_copy_current_assembly_data_to_ftp(self):
        self._create_staging_assembly_folder()
        dest_folder = get_folder_path_for_species_assembly(
            self.release_properties.public_ftp_current_release_folder, SPECIES_FOLDER, ASSEMBLY_ACCESSION)
        os.makedirs(dest_folder, exist_ok=True)

        copy_current_assembly_data_to_ftp(self.assembly_info, self.release_properties, dest_folder)

        for filename in get_release_file_list_for_assembly(self.assembly_info):
            self.assertTrue(os.path.exists(os.path.join(dest_folder, filename)),
                            f"Expected {filename} in dest folder")
        md5file = os.path.join(dest_folder, 'md5checksums.txt')
        self.assertTrue(os.path.exists(md5file))
        self.assertGreater(os.path.getsize(md5file), 0)

    # ------------------------------------------------------------------
    # copy_current_unmapped_files
    # ------------------------------------------------------------------

    def test_copy_current_unmapped_files(self):
        source = os.path.join(self.tmp, 'source_species')
        dest = os.path.join(self.tmp, 'dest_species')
        os.makedirs(source)
        os.makedirs(dest)
        # Create the three expected species-level files
        unmapped_file = os.path.join(source, f'{TAXONOMY}_unmapped_ids.txt.gz')
        for path in [unmapped_file,
                     os.path.join(source, 'md5checksums.txt'),
                     os.path.join(source, 'README_unmapped_rs_ids_count.txt')]:
            open(path, 'w').close()

        copy_current_unmapped_files(source, dest)

        self.assertTrue(os.path.exists(os.path.join(dest, f'{TAXONOMY}_unmapped_ids.txt.gz')))

    def test_hardlink_previous_unmapped_files(self):
        prev_species = os.path.join(self.tmp, 'prev', SPECIES_FOLDER)
        curr_species = os.path.join(self.tmp, 'curr', SPECIES_FOLDER)
        os.makedirs(prev_species)
        os.makedirs(curr_species)
        unmapped_src = os.path.join(prev_species, f'{TAXONOMY}_unmapped_ids.txt.gz')
        with gzip.open(unmapped_src, 'wt') as f:
            f.write('RS123\t1\n')

        hardlink_previous_unmapped_files(prev_species, curr_species)

        expected_name = f'{SPECIES_FOLDER}_unmapped_ids.txt.gz'
        linked_file = os.path.join(curr_species, expected_name)
        self.assertTrue(os.path.exists(linked_file), "Hard-linked file should exist in current species folder")
        self.assertEqual(os.stat(unmapped_src).st_ino, os.stat(linked_file).st_ino,
                         "File should be a hard link (same inode)")
        self.assertTrue(os.path.exists(os.path.join(curr_species, 'md5checksums.txt')))
        self.assertTrue(os.path.exists(os.path.join(curr_species, 'README_unmapped_rs_ids_count.txt')))

    def test_hardlink_previous_unmapped_files_no_file(self):
        source = os.path.join(self.tmp, 'empty_source')
        dest = os.path.join(self.tmp, 'dest')
        os.makedirs(source)
        os.makedirs(dest)
        with self.assertRaises(AssertionError):
            hardlink_previous_unmapped_files(source, dest)

    # ------------------------------------------------------------------
    # publish_assembly_release_files_to_ftp
    # ------------------------------------------------------------------

    def test_publish_assembly_release_files_to_ftp_released(self):
        self._create_staging_assembly_folder()
        current_release = self.release_properties.public_ftp_current_release_folder
        assembly_folder = get_folder_path_for_assembly(current_release, ASSEMBLY_ACCESSION)
        species_folder = get_folder_path_for_species(current_release, SPECIES_FOLDER)
        os.makedirs(assembly_folder, exist_ok=True)
        os.makedirs(species_folder, exist_ok=True)

        publish_assembly_release_files_to_ftp(
            self.assembly_info, self.release_properties, assembly_folder, SPECIES_FOLDER)

        species_assembly_folder = get_folder_path_for_species_assembly(
            current_release, SPECIES_FOLDER, ASSEMBLY_ACCESSION)
        self.assertTrue(os.path.isdir(species_assembly_folder))
        for filename in get_release_file_list_for_assembly(self.assembly_info):
            self.assertTrue(os.path.exists(os.path.join(species_assembly_folder, filename)),
                            f"Expected {filename} in species-assembly folder")
        self._assert_release_readme_symlinks(species_assembly_folder)

    def test_publish_assembly_release_files_to_ftp_not_released(self):
        prev_folder = self._create_previous_assembly_folder()
        current_release = self.release_properties.public_ftp_current_release_folder
        assembly_folder = get_folder_path_for_assembly(current_release, ASSEMBLY_ACCESSION)
        os.makedirs(assembly_folder, exist_ok=True)
        assembly_info = make_assembly_info(should_be_released=False, num_rs_to_release=0)

        publish_assembly_release_files_to_ftp(
            assembly_info, self.release_properties, assembly_folder, SPECIES_FOLDER)

        curr_assembly_folder = get_folder_path_for_species_assembly(current_release, SPECIES_FOLDER,
                                                                    ASSEMBLY_ACCESSION)
        self.assertTrue(os.path.isdir(curr_assembly_folder))
        for filename in get_release_file_list_for_assembly(assembly_info):
            curr_file = os.path.join(curr_assembly_folder, filename)
            self.assertTrue(os.path.exists(curr_file), f"{filename} should exist via hardlink")
            self.assertGreater(os.stat(curr_file).st_nlink, 1,
                               f"{filename} should have nlink > 1 (hard link)")
        self._assert_release_readme_symlinks(curr_assembly_folder)

    def _assert_release_readme_symlinks(self, species_assembly_folder):
        current_release = self.release_properties.public_ftp_current_release_folder
        for readme_file in release_top_level_files_to_copy:
            link_path = os.path.join(species_assembly_folder, readme_file)
            self.assertTrue(os.path.islink(link_path), f"{readme_file} should be a symlink")
            self.assertEqual(os.path.realpath(link_path),
                             os.path.realpath(os.path.join(current_release, readme_file)))

    @patch('publish_release_to_ftp.publish_release_files_to_ftp.create_assembly_name_symlinks')
    def test_full_publish_flow_released_assembly(self, _mock_symlinks):
        self._create_staging_assembly_folder()
        self._create_previous_assembly_folder()

        current_release = self.release_properties.public_ftp_current_release_folder
        assembly_folder = get_folder_path_for_assembly(current_release, ASSEMBLY_ACCESSION)
        species_folder = get_folder_path_for_species(current_release, SPECIES_FOLDER)
        os.makedirs(assembly_folder, exist_ok=True)
        os.makedirs(species_folder, exist_ok=True)

        publish_assembly_release_files_to_ftp(
            self.assembly_info, self.release_properties, assembly_folder, SPECIES_FOLDER)

        # Species-assembly folder populated
        species_assembly_folder = get_folder_path_for_species_assembly(
            current_release, SPECIES_FOLDER, ASSEMBLY_ACCESSION)
        self.assertTrue(os.path.isdir(species_assembly_folder),
                        "by_species/<species>/<assembly> folder should exist")
        for filename in get_release_file_list_for_assembly(self.assembly_info):
            self.assertTrue(os.path.exists(os.path.join(species_assembly_folder, filename)),
                            f"Expected {filename} in species-assembly folder")
        md5file = os.path.join(species_assembly_folder, 'md5checksums.txt')
        self.assertTrue(os.path.exists(md5file), "md5checksums.txt should be written")
        self.assertGreater(os.path.getsize(md5file), 0, "md5checksums.txt should be non-empty")

        # Assembly-level folder created
        self.assertTrue(os.path.isdir(assembly_folder),
                        "by_assembly/<assembly> folder should exist")

    @patch('publish_release_to_ftp.publish_release_files_to_ftp.create_assembly_name_symlinks')
    def test_full_publish_flow_unchanged_assembly(self, _mock_symlinks):
        prev_folder = self._create_previous_assembly_folder()
        current_release = self.release_properties.public_ftp_current_release_folder
        assembly_folder = get_folder_path_for_assembly(current_release, ASSEMBLY_ACCESSION)
        os.makedirs(assembly_folder, exist_ok=True)
        assembly_info = make_assembly_info(should_be_released=False, num_rs_to_release=0)

        publish_assembly_release_files_to_ftp(
            assembly_info, self.release_properties, assembly_folder, SPECIES_FOLDER)

        curr_assembly_folder = get_folder_path_for_species_assembly(current_release, SPECIES_FOLDER,
                                                                    ASSEMBLY_ACCESSION)
        self.assertTrue(os.path.isdir(curr_assembly_folder))
        for filename in get_release_file_list_for_assembly(assembly_info):
            curr_file = os.path.join(curr_assembly_folder, filename)
            prev_file = os.path.join(prev_folder, filename)
            self.assertTrue(os.path.exists(curr_file), f"{filename} should be hard-linked")
            self.assertEqual(os.stat(curr_file).st_ino, os.stat(prev_file).st_ino,
                             f"{filename} should share inode with previous release (hard link)")
            self.assertGreater(os.stat(curr_file).st_nlink, 1,
                               f"{filename} nlink should be > 1")

    # ------------------------------------------------------------------
    # Skip assemblies where all release files are empty
    # ------------------------------------------------------------------

    def test_all_release_data_files_empty(self):
        staging = self._create_staging_assembly_folder(content='##fileformat=VCFv4.2\n#CHROM\tPOS\n')
        self.assertTrue(all_release_data_files_empty(self.assembly_info, staging))

        write_release_file(os.path.join(staging, f'{TAXONOMY}_{ASSEMBLY_ACCESSION}_deprecated_ids.txt.gz'),
                           'rs123\n')
        self.assertFalse(all_release_data_files_empty(self.assembly_info, staging))

    def test_publish_assembly_release_files_to_ftp_skips_empty_released_assembly(self):
        self._create_staging_assembly_folder(content='##fileformat=VCFv4.2\n')
        current_release = self.release_properties.public_ftp_current_release_folder
        assembly_folder = get_folder_path_for_assembly(current_release, ASSEMBLY_ACCESSION)

        publish_assembly_release_files_to_ftp(
            self.assembly_info, self.release_properties, assembly_folder, SPECIES_FOLDER)

        self.assertFalse(os.path.exists(assembly_folder))
        self.assertFalse(os.path.exists(
            get_folder_path_for_species_assembly(current_release, SPECIES_FOLDER, ASSEMBLY_ACCESSION)))

    def test_publish_assembly_release_files_to_ftp_skips_empty_previous_assembly(self):
        prev_folder = get_folder_path_for_species_assembly(
            self.release_properties.public_ftp_previous_release_folder, SPECIES_FOLDER, ASSEMBLY_ACCESSION)
        os.makedirs(prev_folder)
        for filename in get_release_file_list_for_assembly(self.assembly_info):
            write_release_file(os.path.join(prev_folder, filename), '')
        current_release = self.release_properties.public_ftp_current_release_folder
        assembly_folder = get_folder_path_for_assembly(current_release, ASSEMBLY_ACCESSION)
        assembly_info = make_assembly_info(should_be_released=False, num_rs_to_release=0)

        publish_assembly_release_files_to_ftp(
            assembly_info, self.release_properties, assembly_folder, SPECIES_FOLDER)

        self.assertFalse(os.path.exists(assembly_folder))
        self.assertFalse(os.path.exists(
            get_folder_path_for_species_assembly(current_release, SPECIES_FOLDER, ASSEMBLY_ACCESSION)))

    # ------------------------------------------------------------------
    # No empty by_assembly / by_species folders
    # ------------------------------------------------------------------

    def test_publish_assembly_release_files_to_ftp_no_previous_release_folder(self):
        # Not released in this release and nothing in the previous release: nothing to publish
        current_release = self.release_properties.public_ftp_current_release_folder
        assembly_folder = get_folder_path_for_assembly(current_release, ASSEMBLY_ACCESSION)
        assembly_info = make_assembly_info(should_be_released=None, num_rs_to_release=0)

        publish_assembly_release_files_to_ftp(
            assembly_info, self.release_properties, assembly_folder, SPECIES_FOLDER)

        self.assertFalse(os.path.exists(assembly_folder), "by_assembly folder should not be created")
        self.assertFalse(os.path.exists(
            get_folder_path_for_species_assembly(current_release, SPECIES_FOLDER, ASSEMBLY_ACCESSION)))

    def test_publish_assembly_release_files_to_ftp_creates_assembly_folder_with_link(self):
        self._create_previous_assembly_folder()
        current_release = self.release_properties.public_ftp_current_release_folder
        assembly_folder = get_folder_path_for_assembly(current_release, ASSEMBLY_ACCESSION)
        assembly_info = make_assembly_info(should_be_released=False, num_rs_to_release=0)

        publish_assembly_release_files_to_ftp(
            assembly_info, self.release_properties, assembly_folder, SPECIES_FOLDER)

        link_path = os.path.join(assembly_folder, SPECIES_FOLDER)
        self.assertTrue(os.path.islink(link_path))
        self.assertEqual(os.path.realpath(link_path), os.path.realpath(
            get_folder_path_for_species_assembly(current_release, SPECIES_FOLDER, ASSEMBLY_ACCESSION)))

    def test_remove_species_folder_if_empty(self):
        current_release = self.release_properties.public_ftp_current_release_folder
        species_folder = get_folder_path_for_species(current_release, SPECIES_FOLDER)
        os.makedirs(species_folder)
        remove_species_folder_if_empty(self.release_properties, SPECIES_FOLDER)
        self.assertFalse(os.path.exists(species_folder))

        os.makedirs(species_folder)
        write_release_file(os.path.join(species_folder, 'md5checksums.txt'), 'content')
        remove_species_folder_if_empty(self.release_properties, SPECIES_FOLDER)
        self.assertTrue(os.path.exists(os.path.join(species_folder, 'md5checksums.txt')))

    def _publish_taxonomy(self, assembly_info):
        module = 'publish_release_to_ftp.publish_release_files_to_ftp'
        self.release_properties.profile = 'test'
        self.release_properties.private_config_xml_file = 'settings.xml'
        with patch(f'{module}.ReleaseProperties', return_value=self.release_properties), \
                patch(f'{module}.get_metadata_connection_handle', return_value=MagicMock()), \
                patch(f'{module}.get_release_assemblies_info_for_taxonomy', return_value=[assembly_info]), \
                patch(f'{module}.get_current_release_folder_for_taxonomy', return_value=SPECIES_FOLDER), \
                patch(f'{module}.create_assembly_name_symlinks'):
            publish_release_files_to_ftp(RELEASE_VERSION, TAXONOMY)

    def test_publish_release_files_to_ftp_removes_empty_species_folder(self):
        current_release = self.release_properties.public_ftp_current_release_folder
        self._publish_taxonomy(make_assembly_info(should_be_released=None, num_rs_to_release=0))

        self.assertFalse(os.path.exists(get_folder_path_for_species(current_release, SPECIES_FOLDER)))
        self.assertFalse(os.path.exists(get_folder_path_for_assembly(current_release, ASSEMBLY_ACCESSION)))

    def test_publish_release_files_to_ftp_keeps_populated_species_folder(self):
        self._create_previous_assembly_folder()
        current_release = self.release_properties.public_ftp_current_release_folder
        self._publish_taxonomy(make_assembly_info(should_be_released=False, num_rs_to_release=0))

        self.assertTrue(os.path.isdir(
            get_folder_path_for_species_assembly(current_release, SPECIES_FOLDER, ASSEMBLY_ACCESSION)))
        self.assertTrue(os.path.islink(
            os.path.join(get_folder_path_for_assembly(current_release, ASSEMBLY_ACCESSION), SPECIES_FOLDER)))
