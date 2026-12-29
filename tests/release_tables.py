"""Skip marks for tests that need a CORK table climt downloads on first use."""
import pytest


def needs_release_table(name):
    """Skip unless the table is already in the cache: tests don't download it."""
    from climt._components.cork.optics.correlated_k import release_table_path

    path = release_table_path(name)
    return pytest.mark.skipif(not path.is_file(), reason=f"{path} is not in the cache")
