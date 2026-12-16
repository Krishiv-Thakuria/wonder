"""Shared retrieval and prioritization helpers for archived moving object measurements."""
from canfind_known import *
from survey_api import nsc,write
from north_fields import all_visits
import time,argparse
def order(q):
    return pd.concat([q[~(q.sep<3)],q[q.sep<3]])
