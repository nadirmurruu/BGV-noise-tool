#!/usr/bin/env python3
"""Start the local web interface:  python3 serve.py [port]"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bgv_noise_repo.server import main

if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 8000)
