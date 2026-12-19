"""Check that the inventory's compliant entries link to their evidence."""

import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def test_compliant_p10_items_have_implementations_and_records():
    inventory = json.loads(
        (ROOT / "docs/data/p10_status.json").read_text(encoding="utf-8")
    )
    compliant = [item for item in inventory["items"] if "compliant" in item["status"]]
    assert compliant, "Expected at least one compliant P10 computation"

    for item in compliant:
        for group, suffix in (("python", ".py"), ("wolfram", ".wls"), ("records", ".json")):
            paths = item[group]
            assert paths, (item["id"], group)
            for name in paths:
                path = Path(name)
                assert not path.is_absolute() and ".." not in path.parts, name
                assert path.suffix == suffix, name
                assert (ROOT / path).is_file(), name
        assert len(set(item["records"])) >= 2, item["id"]
