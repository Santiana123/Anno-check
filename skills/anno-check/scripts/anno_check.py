import sys
from pathlib import Path

root = Path(__file__).resolve().parent.parent.parent.parent
if (root / "annocheck" / "__main__.py").is_file() and not (
    Path(__file__).parent / "annocheck"
).exists():
    sys.path.insert(0, str(root))
from annocheck.__main__ import main

if __name__ == "__main__":
    main()
