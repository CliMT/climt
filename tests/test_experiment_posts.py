"""The rules for a post in the Experiments section of the docs.

A post is a dated record: it names its version, its figures are files in the repository,
and no change to a component may ask for them to be rebuilt. These tests read the pages
and their manifests only; they do not import climt.
"""
import re
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
EXPERIMENTS = ROOT / "docs" / "experiments"
POSTS = sorted(EXPERIMENTS.glob("*/index.qmd"))
PAGES = [EXPERIMENTS / "index.qmd", *POSTS]
AREAS = {"surface", "atmosphere", "radiation"}
MOST_WORDS = 2100           # of the file, header included
IN_THE_REPOSITORY = re.compile(r"https://github\.com/CliMT/climt/(?:blob|tree)/(?:develop|master)/([^#?]+)")


def name(path):
    return path.parent.name


def header_and_text(path):
    _, header, text = path.read_text(encoding="utf-8").split("---\n", 2)
    return yaml.safe_load(header), text


def links(text):
    """The targets of the Markdown links and images of a page, titles and attributes left out."""
    return re.findall(r"\]\(\s*<?([^)\s>]+)", text)


def anchors(path):
    """The ids of the headings of a page, made as Pandoc makes them, and the ids it sets itself."""
    text = re.sub(r"^(```|~~~).*?^\1", "", path.read_text(encoding="utf-8"), flags=re.M | re.S)
    found = set(re.findall(r"\{[^}]*#([\w.:-]+)[^}]*\}", text))
    for heading in re.findall(r"^#+\s+(.*?)\s*(?:\{[^}]*\})?$", text, flags=re.M):
        plain = re.sub(r"[^\w\s.-]", "", heading.lower())
        found.add(re.sub(r"^[^a-z]+", "", re.sub(r"\s+", "-", plain.strip())))
    return found


@pytest.mark.parametrize("post", POSTS, ids=name)
def test_header_is_complete(post):
    header, _ = header_and_text(post)
    missing = [key for key in ("title", "description", "date", "author", "categories") if not header.get(key)]
    assert not missing
    assert len(AREAS & set(header["categories"])) == 1


@pytest.mark.parametrize("post", POSTS, ids=name)
def test_folder_carries_the_date(post):
    header, _ = header_and_text(post)
    assert name(post).startswith(f"{header['date']}-")


@pytest.mark.parametrize("post", POSTS, ids=name)
def test_opens_as_a_dated_record(post):
    _, text = header_and_text(post)
    opening = " ".join(text.split()[:80])
    assert "dated record" in opening
    assert "climt 1." in opening


@pytest.mark.parametrize("post", POSTS, ids=name)
def test_is_not_too_long(post):
    assert len(post.read_text(encoding="utf-8").split()) <= MOST_WORDS


@pytest.mark.parametrize("page", PAGES, ids=name)
def test_figures_and_linked_files_exist(page):
    _, text = header_and_text(page)
    lost = []
    for target in links(text):
        ours = IN_THE_REPOSITORY.match(target)
        if ours:
            path = ROOT / ours.group(1)
        elif re.match(r"[a-z]+:|#", target):
            continue
        else:
            path = page.parent / target.split("#")[0]
        if not path.exists():
            lost.append(target)
    assert not lost


@pytest.mark.parametrize("page", PAGES, ids=name)
def test_linked_sections_exist(page):
    _, text = header_and_text(page)
    lost = []
    for target in links(text):
        file, _, section = target.partition("#")
        if section and not re.match(r"[a-z]+:", target):
            if section not in anchors(page.parent / file if file else page):
                lost.append(target)
    assert not lost


@pytest.mark.parametrize("post", POSTS, ids=name)
def test_no_component_can_make_a_post_stale(post):
    manifest = post.parent / "sources.yml"
    if not manifest.exists():
        return
    artifacts = yaml.safe_load(manifest.read_text(encoding="utf-8"))["artifacts"]
    assert not [entry["out"] for entry in artifacts if entry.get("manual") is not True]


@pytest.mark.parametrize("page", PAGES, ids=name)
def test_names_no_private_repository(page):
    assert not re.search(r"climt-research|climt-paper-tasks", page.read_text(encoding="utf-8"))


def test_index_lists_the_posts_by_category():
    header, text = header_and_text(EXPERIMENTS / "index.qmd")
    assert header["listing"]["categories"] is True
    assert "end to end" not in text


def test_a_stale_artifact_stops_the_docs_build():
    workflow = yaml.safe_load((ROOT / ".github" / "workflows" / "docs.yml").read_text(encoding="utf-8"))
    steps = workflow["jobs"]["build-deploy"]["steps"]
    check = [step for step in steps if "build_experiments.py --check" in step.get("run", "")]
    assert len(check) == 1
    assert not check[0].get("continue-on-error")
