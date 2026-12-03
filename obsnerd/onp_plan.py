import logging
from aocalendar import aocalendar
from . import LOG_FILENAME, LOG_FORMATS, __version__, on_sys, approx_equal, on_observation
from odsutils import logger_setup, locations
from param_track import param_track_timetools as ttools
from astropy.coordinates import SkyCoord
import astropy.units as u
from astropy.time import TimeDelta
import matplotlib.pyplot as plt
from copy import copy, deepcopy
import numpy as np
from param_track import Parameters


logger = logging.getLogger(__name__)
logger.setLevel('DEBUG')  # Set to lowest

ODS_USE_DEF = {'y': "use with ods",
               'n': "use without ods",
               's': "skip (don't use)"}


import colorsys

def generate_colors(n):
    """
    Generate a list of N optimally spaced colors using HSL color space.
    
    Parameters:
    n (int): Number of colors to generate.
    
    Returns:
    list: List of RGB color tuples.

    """    
    colors = []
    for i in range(n):
        hue = i / n  # Evenly spaced hues around the color wheel
        rgb = colorsys.hsv_to_rgb(hue, 1, 1)  # Full saturation and value
        colors.append('#{:02x}{:02x}{:02x}'.format(*(int(c * 255) for c in rgb)))  # Convert to hex
    
    return colors

class Plan:
    def __init__(self, conlog='INFO', filelog=False, config_file='parameters.yaml:obsinfo', loc='ata'):
        self.location = locations.Location(name=loc)
        self.log_settings = logger_setup.Logger(logger, conlog=conlog, filelog=filelog, log_filename=LOG_FILENAME,
                                                conlog_format=LOG_FORMATS['conlog_format'], filelog_format=LOG_FORMATS['filelog_format'])
        logger.info(f"{__name__} ver. {__version__}")
        self.minimum_duration = TimeDelta(0.0, format='sec')
        self.el_limit = None
        self.tracks = {}
        self.config_file = config_file

    def setupcal(self):
        self.this_cal = aocalendar.Calendar(calfile='now', path=self.log_settings.path, conlog=self.log_settings.conlog,
                                            filelog=self.log_settings.filelog, start_new=True, loc=self.location)
        self.this_cal.get_current_time()
        lst = f"{int(self.this_cal.current_lst.hms.h):02d}:{int(self.this_cal.current_lst.hms.m):02d}:{int(self.this_cal.current_lst.hms.s):02d}"
        logger.info(f"Current LST:  {lst}")

    def test_obs(self, az, el, freq=[1990.0, 1999.0, 1981.0, 2400.0], start_in_sec=10*60, obs_len_sec=8 * 60):
        """
        Schedule a test observation.  HASN'T BEEN UPDATED YET -- DON't USE.

        Parameters
        ----------
        az : float
            Azimuth in degrees
        el : float
            Elevation in degrees
        obs_len_min : float, optional
            Observation length in minutes, by default 8 * 60

        Returns
        -------
        bool
            True if observation is possible, False otherwise.
        """
        self.setupcal()
        self.tref = ttools.t_delta('now', start_in_sec + obs_len_sec/2.0, 's')
        self.start = ttools.t_delta('now', start_in_sec, 's')
        self.stop = ttools.t_delta(self.start, obs_len_sec, 's')
        obscoord = SkyCoord(alt = el*u.deg, az = az*u.deg, obstime = self.tref, frame = 'altaz', location = self.this_cal.location.loc)
        radec = obscoord.transform_to('gcrs')
        self.this_cal.ods.get_defaults(self.default_ods_default_file)
        self.this_cal.ods.new_record(src_id='Asource', src_ra_j2000_deg=radec.ra.deg, src_dec_j2000_deg=radec.dec.deg,
                                     src_start_utc=self.start, src_end_utc=self.stop,
                                     freq_lower_hz=freq[0] * 1E6, freq_upper_hz=freq[0] * 1E6)
        self.this_cal.ods.new_record(src_id='Asource', src_ra_j2000_deg=radec.ra.deg, src_dec_j2000_deg=radec.dec.deg,
                                     src_start_utc=self.start, src_end_utc=self.stop,
                                     freq_lower_hz=freq[1] * 1E6, freq_upper_hz=freq[1] * 1E6)
        self.this_cal.ods.view_ods()
        self.this_cal.ods.post_ods('test_ods.json')

    def get_tracks(self, satname, start, duration, auto=False, el_limit=15.0, DTC_only=True, time_resolution=10, generate_from='sopp'):
        """
        Get satellite tracks for satellites regex-found from 'satname'.

        This reads into self.tracks satellites found in SOPP, it is keyed on the satellite name.
        self.tracks = {'satname': [ObservationClass1, ObservationClass2, ...]}
            each ObservationClass# above has Parameters as a Parent Class.

        Parameters
        ----------
        satname : str
            Regex string to find satellites.
        start : ods_timetools time input
            Start time of the observation (UTC)
        duration : float
            Duration of the observation (minutes)
        freq_unit : str, optional
            Frequency unit, by default 'MHz'
        el_limit : float, optional
            Minimum elevation limit in degrees, by default 15.0
        DTC_only : bool, optional
            If True, only DTC tracks are returned, by default True
        time_resolution : int, optional
            Time resolution in seconds, by default 10
        generate_from : str, optional
            How to get satellite data, by default 'sopp'

        """
        if self.el_limit is None:
            self.el_limit = el_limit * u.deg
        else:
            logger.warning(f"Using el_limit: {self.el_limit}")
        init_file='parameters.yaml:observations'
        start = ttools.interpret_date(start)
        self.tracks = {}
        if generate_from == 'sopp':
            logger.info(f"SOPP not using frequency.")
            freqs = False
            from tle_ddtools import sopp_engine
            contains = 'DTC' if DTC_only else None
            satname = None if satname == '*' else satname
            ttracks = sopp_engine.main(start, duration_min=duration, satname=satname, frequency_MHz=freqs, el_limit_deg=el_limit,
                                           contains=contains, time_resolution_sec=time_resolution, verbose=False, show_plots=False)
            if not(len(ttracks)):
                logger.warning(f"No satellites found above {self.el_limit}")
                return
            logger.info(f"Found the following {len(ttracks)} satellites above {self.el_limit}")  #: {', '.join(self.tracks.keys())}")
            # Convert ttracks to Observation objects
            for sat, tracks in ttracks.items():
                self.tracks[sat] = []
                for track in tracks:
                    this_track = on_observation.Observation(ptnote=track.source, ptinit=init_file, **(vars(track)))
                    this_track.calc_properties()
                    self.tracks[sat].append(this_track)
            self.plot_track_summary(satname='all')
        elif generate_from == 'spacex':
            from . import spacex_api
            print("WORKING ON IT")
        else:
            logger.error(f"Unknown generator: {generate_from}")
            return
        # Convert ttracks to Observation objects
        for sat, tracks in ttracks.items():
            self.tracks[sat] = []
            for track in tracks:
                this_track = on_observation.Observation(ptnote=track.source, ptinit=init_file, **(vars(track)))
                this_track.calc_properties()
                self.tracks[sat].append(this_track)
        if auto:
            self.choose_tracks(auto=auto)
        else:
            print("Now run `plan.choose_tracks(auto=True)` to select tracks for observation.")

    def plot_track_summary(self, satname='all', show_az_transit_track=False):
        now = ttools.interpret_date('now')
        line_styles = ['-', '--', '-.', ':']
        if satname == 'all':
            satname = list(self.tracks.keys())
        elif not isinstance(satname, list):
            satname = [satname]
        plt.figure('Track Summary')
        clr_list = generate_colors(len(satname))
        for j, sat in enumerate(satname):
            this_color = clr_list[j]
            this_ls = line_styles[j % len(line_styles)]
            labelled = False
            for i, track in enumerate(self.tracks[sat]):
                if track.duration < self.minimum_duration:
                    continue
                if not labelled:
                    plt.plot(track.time.datetime, track.el, color=this_color, ls=this_ls, label=sat)
                    labelled = True
                else:
                    plt.plot(track.time.datetime, track.el, color=this_color, ls=this_ls)
                plt.plot(track.time[track.imax].datetime, track.el[track.imax].value, 'c.')
                plt.text(track.time[track.imax].datetime, track.el[track.imax].value, f"{i}")
                if show_az_transit_track:
                    plt.plot(track.time.datetime, track.az, color=this_color, ls='--')
                    plt.plot(track.time[track.imax].datetime, track.az[track.imax].value, 'c.')
                    plt.text(track.time[track.imax].datetime, track.az[track.imax].value, f"{i}")
                else:
                    plt.text(track.time[track.imax].datetime, self.el_limit.value, f"{track.az[track.imax].value:.0f}")
            now = ttools.interpret_date('now')
        axlim = plt.axis()
        plt.plot([now.datetime, now.datetime], [axlim[2], axlim[3]], 'g--')
        plt.axis(ymin=axlim[2], ymax=axlim[3])
        plt.legend()

    def choose_tracks(self, auto=True, obslen_min=8, obsel_deg=25, keyhole_deg=84.0):
        """
        Interactive chooser of tracks to use -- edits the Track instances.

        This generates self.track_list, which is a dictionary keyed on (time-to-transit in sec, satname) tuple

        Parameters
        ----------
        auto : bool
            If True, automatically choose tracks, by default False
        obslen_min : float
            Observation length in minutes, by default 8
        obsel_deg : float
            Minimum el_limit to show in degrees, by default 25
        keyhole_deg : float
            Keyhole angle in degrees, by default 84.0

        """
        self.auto = auto
        self.obslen = TimeDelta(obslen_min * 60.0, format='sec')
        if auto:
            if isinstance(auto, bool):
                track_separation = 1.75 * self.obslen
            else:
                track_separation = TimeDelta(auto * 60.0, format='sec')
            print(f"Automatically choosing tracks at {track_separation.to_value('sec') / 60.0:.1f} min separation.")
        self.track_list = {}
        now = ttools.interpret_date('now')
        for sat in self.tracks:
            for i, track in enumerate(self.tracks[sat]):
                left = (track.time[track.imax] - track.time[0]).to_value('sec')
                right = (track.time[-1] - track.time[track.imax]).to_value('sec')
                if not approx_equal(left, right, rel_tol=0.1):
                    continue
                dt = track.time[track.imax] - now
                key = (int(dt.to_value('sec')), sat)
                self.track_list[key] = {"sat": sat, "track": i, "use": 's'}
                track.ptadd(iobs=None, use='s')
        if not auto:
            print("Choose for the following satellite tracks:")
            print("\ty - use and implement ods record")
            print("\tn - use but don't implement ods record")
            print("\ts - skip track")
            print("\te - end choosing tracks\n")
        last_one = ttools.interpret_date('yesterday')
        keep = {}
        for key in sorted(self.track_list.keys()):
            entry = self.track_list[key]
            track = self.tracks[entry['sat']][entry['track']]
            if track.el[track.imax].to_value('deg') < obsel_deg or track.el[track.imax].to_value('deg') > keyhole_deg:
                continue
            ind = track.imax
            t_m = key[0] / 60.0
            if auto:
                if track.time[ind] - last_one > track_separation:
                    entry['use'] = input(f"ODS for {track.source} at {track.time[ind].datetime.strftime('%m-%d %H:%M')} ({t_m:.0f}m) -- {track.el[ind].to_value('deg'):.0f}\u00b0 (y/n)? ")
            else:
                entry['use'] = input(f"{sat}/{i} -- {track.el[ind].to_value('deg'):.0f}\u00b0 @ {track.time[ind].datetime.strftime('%m-%d %H:%M')} ({t_m:.0f}m) (y/n/s/e):  ")
            if entry['use'] == 'e':
                print("Ending track selection.")
                entry['use'] = 's'
                break
            elif entry['use'] in ['y', 'n']:
                last_one = copy(track.time[ind])
                track.ptset(iobs=ind, use=entry['use'])
                plt.plot(track.time[ind].datetime, track.el[ind].value, 'ro')
                print(f"\t{ODS_USE_DEF[track.use]} {track.source} at {track.time[ind].datetime.strftime('%m-%d %H:%M')} ({t_m:.0f}m) -- {track.el[ind].to_value('deg'):.0f}\u00b0")
                keep[key] = deepcopy(track)
        self.tracks = keep
        if auto:
            self.make_obsinfo(write_to_clipboard=True)
        else:
            print("Now run plan.make_obsinfo() to write the obsinfo file.")

    def make_obsinfo(self, decimal_places=1, write_to_clipboard=False):
        """
        After choosing tracks, write the obsinfo.npz file, also include obsinfo.json for human readability.

        Parameters
        ---------
        decimal_places : int, optional
            Number of decimal places to use for filenames, by default 1
        write_to_clipboard : bool, optional
            If True, write the obsinfo filename to the clipboard (macOS only), by default False

        """
        obslen_TD2 = self.obslen / 2.0
        self.start_mjd = None
        for key, track in self.tracks.items():
            tobs =  track.time[track.iobs]
            tstart = tobs - obslen_TD2
            if tstart < track.time[0]:
                istart = 0
            else:
                istart = np.where(track.time > tstart)[0][0] - 1
            tstop = tobs + obslen_TD2
            if tstop > track.time[-1]:
                istop = len(track.time) - 1
            else:
                istop = np.where(track.time < tstop)[0][-1] + 1
            track.ptadd(istart=istart, istop=istop, tobs=tobs, start=tstart, stop=tstop)
            mjd = track.time[istart].mjd
            if self.start_mjd is None or mjd < self.start_mjd:
                self.start_mjd = copy(mjd)
            # track.set_obsid(time=mjd)
        obsinfofn = on_sys.make_obsinfo_filename(self.start_mjd, decimal_places=decimal_places)
        self.obsinfo = Parameters(filename=obsinfofn, ptverbose=False, ptstrict=True, ptinit='parameters.yaml:obsinfo')
        self.write_observations_to_obsinfo()
        clipcmd = f"scp {obsinfofn} sonata@obs-node1.hcro.org:rfsoc_obs_scripts/p054/obsinfo_rados.npz"
        if write_to_clipboard:
            from param_track.param_track_support import write_to_clipboard
            write_to_clipboard(clipcmd)
            print(f"Written to clipboard:  {clipcmd}")
        else:
            print(f"Copy the obsinfo file:  {clipcmd}")


    def write_observations_to_obsinfo(self):
        """
        This updates the individual observation information for the obsinfo file based on the tracks that were chosen.
        It also writes the obsinfo.npz and obsinfo.json files.
        
        """
        from astropy.coordinates import angular_separation
        import numpy as np
        import json
        self.obsinfo.observations = []
        serobsj = []
        for track_info in sorted(self.tracks.keys()):
            track = self.tracks[track_info]
            track.ods = True if track.use == 'y' else False
            track.off_time = []
            track.off_angle = []
            for i in range(track.istart, track.istop+1):
                toff = (track.time[i] - track.tobs).to_value('sec')
                aoff = angular_separation(track.ra[i], track.dec[i], track.ra[track.iobs], track.dec[track.iobs]) * np.sign(toff)
                track.off_time.append(np.round(toff, 1))
                track.off_angle.append(np.round(aoff.to_value('deg'), 2))
            track.ra = track.ra[track.iobs]
            track.dec = track.dec[track.iobs]
            track.az = track.az[track.iobs]
            track.el = track.el[track.iobs]
            track.time = track.time[track.iobs]
            track.distance = track.distance[track.iobs]
            self.obsinfo.observations.append(track)
            serobsj.append(json.loads(track.pt_to_dict(serialize='json')))
        print(f"Writing obsinfo to {self.obsinfo.filename}", end='')
        data=self.obsinfo.pt_to_dict()
        np.savez(self.obsinfo.filename, data=data)
        # Now dump to json for human readability
        jsonfile = self.obsinfo.filename.replace('.npz', '.json')
        print(f" and {jsonfile}")
        outj = json.loads(self.obsinfo.pt_to_dict(serialize='json'))
        outj['observations'] = serobsj  # put in reserialized observations
        with open(jsonfile, 'w') as f:
            json.dump(outj, f, indent=4)