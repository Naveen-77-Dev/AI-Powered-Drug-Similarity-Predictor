#!/usr/bin/env python3
"""
AI-powered Drug Similarity Predictor
Main entry point for the CLI application
"""

import sys
import os
sys.path.append(os.path.join(os.path.dirname(__file__), 'src'))

from src.cli import main

if __name__ == "__main__":
    main()