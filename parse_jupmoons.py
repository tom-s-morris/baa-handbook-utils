#!/usr/bin/python3
# parse_jupmoons.py

# Copyright © 2026 Thomas Morris/British Astronomical Association

# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the “Software”), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in
# all copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED “AS IS”, WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

import csv
import datetime as dt
import statistics
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde
from itertools import zip_longest

MONTH=0
DAY=1
HOUR=2
MINUTE=3
SATELLITE=4
EVENT=5
EVENT_TYPE=6


def sort_by_date(item):
    # Order by number of 'minutes' since beginning of the year using 31 days
    # per month.
    return item[MONTH] * 44640 + item[DAY] * 1440 + item[HOUR] * 60 + item[MINUTE]

event_data = []

def find_next(event_enum, sat, event, event_type):
    idx = event_enum[0]

    # In rare cases for satellites III and IV, the sequence is:
    #   EcD -> EcR, OcD -> OcR (before opposition, eclipse precedes occ.)
    #   OcD -> OcR, EcD -> EcR (after opposition)
    if event == 'EC':
        event_p = 'OC'
    elif event == 'OC':
        event_p = 'EC'
    else:
        event_p = None

    for event2 in event_data[idx+1:]:
        if event2[SATELLITE] == sat and event2[EVENT] == event and event2[EVENT_TYPE] == event_type:
            return event2
        elif event2[SATELLITE] == sat and event2[EVENT] == event_p and event2[EVENT_TYPE] == event_type:
            return event2
    return None

def convert_type(row):
    # Update numeric type for day, hour, min
    if len(row) != 6:
        print("Warning: unexpected data length, should be 6")
        return []
    return [int(row[0]), int(row[1]), int(row[2]), row[3], row[4], row[5]]

# *********************************************************
# Read the Jupiter moon events data from a CSV file.
# The expected data format is that used in the ICCME table:

# https://ftp.imcce.fr/pub/ephem/satel/phenjupiter/ftp_jupiter_Events_UT_2026.txt
#   YY,month,[day,hour(UT),min(UT),satellite,event,event_type] repeated 4x
#   Some repeats may be blank.
# satellite: I=Io, II=Europa III=Ganymede IV=Callisto
# event: SH=shadow TR=transit EC=eclipse OC=occultation
# event_type: I=ingress E=egress D=disappearance R=reappearance
# *********************************************************
with open("ftp_jupiter_Events_UT_2026.csv") as csv_file:
    rd = csv.reader(csv_file, delimiter=",")
    next(rd, None)  # skip the header row
    for row in rd:
        year = int(row[0])
        month = int(row[1])
        for t in range(4):
            if row[2+t*6] != '':
                event_data.append([month] + convert_type(row[2+t*6:8+t*6]))

event_data.sort(key=sort_by_date)

print(f"Found {len(event_data)} events.")
paired_events = []

# *********************************************************
# Match paired events
# (ingress, egress) or (disappearance, reappearance)
# *********************************************************
for ev_enum in enumerate(event_data):
    ev = ev_enum[1] # Current event
    sat = ev[SATELLITE]
    event = ev[EVENT]
    event_type = ev[EVENT_TYPE]

    ev2 = None
    if event_type == 'I':
        ev2 = find_next(ev_enum, sat, event, 'E')
    elif event == 'EC' and event_type == 'D':
        # Before opposition, the satellite disappears during eclipse and
        # reappears from occultation behind Jupiter.
        ev2 = find_next(ev_enum, sat, 'OC', 'R')
    elif event == 'OC' and event_type == 'D':
        # After opposition the sequence is reversed.
        ev2 = find_next(ev_enum, sat, 'EC', 'R')
    else:
        continue

    if ev2 is not None:
        paired_events.append( (ev,ev2) )
    else:
        print("Warning: no match found for: ", ev)

def time_diff(ev1, ev2):
    t1 = ev1[HOUR] * 60 + ev1[MINUTE]
    t2 = ev2[HOUR] * 60 + ev2[MINUTE]
    if t2 < t1:
        return 1440 + t2 - t1
    return t2 - t1

# *********************************************************
# Statistics for the duration of transit/occultations
# *********************************************************
pairs_dict = dict()
satellites = ['I', 'II', 'III', 'IV']
for sat in satellites:
    pairs_dict[sat] = []

for ev_pair in paired_events:
    pairs_dict[ev_pair[0][SATELLITE]].append(time_diff(ev_pair[0], ev_pair[1]))

for sat in satellites:
    if pairs_dict[sat]:
        m = statistics.mean(pairs_dict[sat])
        var = statistics.variance(pairs_dict[sat], m)
        print(f"Sat {sat} mean/variance of the event durations: {m:6.1f}/{var:6.1f} minutes.")

def gen_duration_data():
    f1_hat = gaussian_kde(pairs_dict['I'])
    f2_hat = gaussian_kde(pairs_dict['II'])
    f3_hat = gaussian_kde(pairs_dict['III'])
    f4_hat = gaussian_kde(pairs_dict['IV'])
    xarr = [i/2 for i in range(200, 800)]
    y1arr = [f1_hat(x) for x in xarr]
    y2arr = [f2_hat(x) for x in xarr]
    y3arr = [f3_hat(x) for x in xarr]
    y4arr = [f4_hat(x) for x in xarr]

def plot_gaussian_fit():
    gen_duration_data()
    plt.plot(xarr, y1arr)
    plt.plot(xarr, y2arr)
    plt.plot(xarr, y3arr)
    plt.plot(xarr, y4arr)
    plt.xlabel("Eclipse/Occult. duration (mins)")
    plt.ylabel("Frequency")
    plt.savefig("parse_jupmoons_plot.png", dpi=300)

#plot_gaussian_fit()


# *********************************************************
# BAA Table output
# For Jupiter Satellite phenomena in the Handbook

# MM,DD, EcD,EcR,OcD,OcR, ShI,ShE,TrI,TrE
#  after opposition:
# MM,DD, OcD,OcR,EcD,EcR, TrI,TrE,ShI,ShE
# *********************************************************
YEAR = 2026
opp_date =  dt.date(YEAR, 1, 10)
conj_date = dt.date(YEAR, 7, 29)

# 1. Pair up eclipse/occultation events. Note that the time sequence
#    is reversed after opposition and solar conjunction due to the
#    geometry of Sun-Earth-Jupiter.

class EventGroup:
    '''
    EventGroup:
    Group multiple event pairs: occult/eclipse, eclipse/occult and transit/shadow transit,
    shadow transit/transit for the BAA Handbook presentation.
    For example, a shadow transit precedes/follows a satellite transit, depending
    on the time of opposition and solar conjunction.
    '''
    def __init__(self, idx, ev_pair):
        start = ev_pair[0]
        self.date = dt.date(YEAR, start[MONTH], start[DAY])
        self.sat = start[SATELLITE]
        self.event = start[EVENT]
        # Start event is disappearance or ingress
        assert start[EVENT_TYPE] == 'D' or start[EVENT_TYPE] == 'I'
        self.event_group = []
        self.event_group.append(ev_pair)
        self.search_idx = idx

    # Event sequence changes between opposition/conjunction
    def is_before_opposition(self):
        if opp_date < conj_date:
            return self.date < opp_date or self.date > conj_date
        else:
            return self.date < conj_date or self.date > opp_date

    def is_event_first_in_group(self, event):
        if self.is_before_opposition():
            return event in ['EC', 'SH']
        else:
            return event in ['OC', 'TR']

    # Return true if both (start,end) events match
    def is_event_same(self):
        ev_pair = self.event_group[0]
        return ev_pair[0][EVENT] == ev_pair[1][EVENT]

    def add_pair(self, idx, ev_pair):
        # Index into timeline for search
        self.search_idx = idx
        self.event_group.append(ev_pair)

    def find_next_pair(self, event):
        try:
            for p2 in paired_events[self.search_idx+1:]:
                if p2[0][SATELLITE] == self.sat:
                    # Expect the event to immediately follow the current one
                    start2 = p2[0]
                    # NOTE: this is only true near equinox. Otherwise the expected
                    # transit/shadow transit may miss the disk of Jupiter. Check WinJupos.
                    # Print a warning and continue.
                    assert start2[EVENT] == event
                    assert start2[EVENT_TYPE] == 'D' or start2[EVENT_TYPE] == 'I'
                    return p2
            return None
        except AssertionError:
            print(f"Warning: event {event}, pair {paired_events[self.search_idx]}, candidate pair {p2}")
            #raise RuntimeError(f"Unexpected event {start2[EVENT]} while parsing first event {event}")

    def add_next_pair(self):
        if self.event == 'EC' or self.event == 'OC':
            # Nothing to do if eclipse_D->occult_R or occult_D->eclipse_R
            if not self.is_event_same():
                return
            if self.is_before_opposition() and self.event == 'EC':
                r = self.find_next_pair('OC')
            elif not self.is_before_opposition() and self.event == 'OC':
                r = self.find_next_pair('EC')
        else:
            if self.is_before_opposition() and self.event == 'SH':
                r = self.find_next_pair('TR')
            elif not self.is_before_opposition() and self.event == 'TR':
                r = self.find_next_pair('SH')
        if r is not None:
            self.event_group.append(r)

    def print_month_day(self):
        if len(self.event_group) == 1:
            end_day = self.event_group[0][1][DAY]
        else:
            end_day = self.event_group[1][1][DAY]

        if self.date.day == end_day:
            return "%d, %d, " % (self.date.month, self.date.day)
        else:
            return "%d, %d/%d, " % (self.date.month, self.date.day, end_day)

    def print_event_pair(self, ev_pair):
        ev1 = ev_pair[0]
        ev2 = ev_pair[1]
        return "%02d:%02d,%02d:%02d, " % (ev1[HOUR], ev1[MINUTE], ev2[HOUR], ev2[MINUTE])

    # Use when the events overlap
    # e.g. Occultation D -> Eclipse R, or Eclipse D -> Occultation R
    def print_event_pair2(self, ev_pair):
        ev1 = ev_pair[0]
        ev2 = ev_pair[1]
        return "%02d:%02d,, ,%02d:%02d, " % (ev1[HOUR], ev1[MINUTE], ev2[HOUR], ev2[MINUTE])

    def print_events(self):
        if len(self.event_group) == 1:
            ev_pair = self.event_group[0]
            sat_str = "%s," % self.sat
            ev1_event = ev_pair[0][EVENT]
            ev2_event = ev_pair[1][EVENT]
            if ev1_event != ev2_event:
                return sat_str + self.print_event_pair2(ev_pair)
            else:
                if self.is_before_opposition() and ev1_event in ['EC', 'SH']:
                    return sat_str + self.print_event_pair(ev_pair) + " ,,,"
                elif not self.is_before_opposition() and ev1_event in ['OC', 'TR']:
                    return sat_str + self.print_event_pair(ev_pair) + " ,,,"
                else:
                    return sat_str + ",,, " + self.print_event_pair(ev_pair)

        else:
            ev_pair = self.event_group[0]
            ev_pair2 = self.event_group[1]
            return "%s," % (self.sat) + self.print_event_pair(ev_pair) + self.print_event_pair(ev_pair2)

    def print_all(self):
        print(self.event + ", " + self.print_month_day() + self.print_events())

ecl_occult_events = []
transit_events = []
def pair_eclipse_occults():
    for (idx,ev_pair) in enumerate(paired_events):
        event = ev_pair[0][EVENT]
        event_type = ev_pair[0][EVENT_TYPE]
        # FIXME: January 0, December 32 are valid
        if ev_pair[0][DAY] == 0 or ev_pair[0][DAY] == 32:
            continue
        event_g = EventGroup(idx, ev_pair)
        # Skip event pairs which follow the start event in an event group
        if not event_g.is_event_first_in_group(event):
            continue
        event_g.add_next_pair()
        if event in ['EC', 'OC']:
            ecl_occult_events.append(event_g)
        else:
            transit_events.append(event_g)

# *********************************************************
# BAA table format:
# Events are grouped by month with transiting events
# interleaved to make good use of the page.
# Date    | Eclipse/Occult.  | Date    | Transit/Shadow
# MM | DD | SAT |t1|t2|t3|t4 | MM | DD | SAT |t1|t2|t3|t4 
# *********************************************************
def write_table(fp, month):
    empty_row = ",,,,,,,"
    ecl_monthly = [x for x in ecl_occult_events if x.date.month == month]
    trans_monthly = [x for x in transit_events if x.date.month == month]
    for (ecl_g, trans_g) in zip_longest(ecl_monthly, trans_monthly):
        if ecl_g is None:
            data_str = empty_row + trans_g.print_month_day() + trans_g.print_events()
        elif trans_g is None:
            data_str = ecl_g.print_month_day() + ecl_g.print_events() + empty_row
        else:
            data_str = ecl_g.print_month_day() + ecl_g.print_events() + trans_g.print_month_day() + trans_g.print_events()
        fp.write(data_str + "\n")

filename = "jupmoons.csv"
fp = open(filename, "w")
if not fp:
    raise RuntimeError(f"Error: file {filename} could not be opened.")

pair_eclipse_occults()
for month in range(1,13):
    write_table(fp, month)
fp.close()

