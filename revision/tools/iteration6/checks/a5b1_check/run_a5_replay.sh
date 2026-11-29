#!/bin/bash
cd "$(dirname "$0")"
echo 900 > /proc/self/oom_score_adj 2>/dev/null
nice -n 10 ../../../.venv/bin/python -W ignore a5_replay_all.py
echo REPLAYDONE
