''' Simple sunglint computation for different wave slope statistics based on Cox-Munk model

Usage:
  coxmunk <sza> <wind_speed> [--stats <stats>] [--wind_azi <wind_azi>] [--shadow] [--slope] [--figname <figname>]
  coxmunk -h | --help
  coxmunk -v | --version

Options:
  -h --help        Show this screen.
  -v --version     Show version.

  <sza>     Solar zenith angle in deg.
  <wind_speed>  Wind speed in m/s.
  --stats stats  Statistics used in Cox and Munk model:
                    - `cm_iso`, original isotropic Cox Munk statistics
                    - `cm_dir`, historical values from directional COX MUNK
                    - `bh2006`, reassessment from Breon Henriot 2006 JGR
                    - `cm_iso_t`, isotropic Student t (heavy tail, nu=7)
                    - `cm_iso_mix`, isotropic Gaussian + 5% wide slopes (heavy tail)
                    [default: cm_iso]
  --wind_azi wind_azi  Azimuth of wind direction from the Principal plane
                        [default: 0]
  --slope    If set, output figure of wave slope values
  --shadow   If set, computation of the hiding and shadowing effects of wave heights
  --figname figname   Path to save figure (ex: ./illustration/coxmunk_fig_39_14.2_bh2006_75.png)

'''

from docopt import docopt

import numpy as np
import cmocean as cm
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1 import make_axes_locatable
from matplotlib.font_manager import FontProperties

import coxmunk.coxmunk as coxmunk


class plot():
    '''
    Polar plots of sunglint quantities as a function of viewing geometry.

    Parameters
    ----------
    font : dict, optional
        Matplotlib font properties used for the titles
        (default: serif, black, size 18).
    '''

    def __init__(self, font=None):
        # ----------------------------
        # set plotting styles

        plt.rcParams.update({'font.size': 18})

        if font == None:
            font = {'family': 'serif',
                    'color': 'black',
                    'weight': 'normal',
                    'size': 18,
                    }
        self.font = font

    def label_polplot(self, ax, yticks=[20., 40., 60.], ylabels=[r'$20^{\circ}$', r'$40^{\circ}$', r'$60^{\circ}$']):
        '''
        Format a polar axis: zenith-angle ticks along the radius and azimuth 0
        pointing down (Sun side).

        Parameters
        ----------
        ax : matplotlib.projections.polar.PolarAxes
            Axis to format.
        yticks : list of float, optional
            Radial tick positions (viewing zenith angle, deg).
        ylabels : list of str, optional
            Radial tick labels.
        '''

        ax.set_yticks(yticks)
        ax.set_yticklabels(ylabels)
        ax.set_theta_zero_location("S")
        ax.set_theta_direction(1)
        return

    def add_polplot(self, ax, r, theta, values, title="", scale=True, nlayers=50, cmap=cm.cm.delta, cmap_sym=False,
                    colfmt='%0.1e',
                    pad=0.1, fraction=0.034, **kwargs):
        '''
        Draw filled contours of ``values`` on a polar axis.

        Parameters
        ----------
        ax : matplotlib.projections.polar.PolarAxes
            Axis to draw on.
        r : array_like
            Radial coordinates (viewing zenith angle, deg).
        theta : array_like
            Angular coordinates (relative azimuth, deg).
        values : array_like
            Values to plot, shape ``(len(theta), len(r))``.
        title : str, optional
            Axis title.
        scale : bool, optional
            If True, add a colorbar.
        nlayers : int, optional
            Number of contour levels.
        cmap : matplotlib.colors.Colormap, optional
            Colormap (default ``cmocean.cm.delta``).
        cmap_sym : bool, optional
            If True, use color limits symmetric around zero.
        colfmt : str, optional
            Colorbar tick format.
        pad, fraction : float, optional
            Colorbar placement, passed to :func:`matplotlib.pyplot.colorbar`.
        **kwargs
            ``vmin``/``vmax`` set the color limits; all keywords are passed to
            :meth:`~matplotlib.axes.Axes.contourf`.

        Returns
        -------
        matplotlib.contour.QuadContourSet
        '''

        theta = np.radians(theta)
        self.label_polplot(ax)
        ax.set_title(title, fontdict=self.font, pad=30)

        min_, max_ = np.nanmin(values), np.nanmax(values)
        if np.abs(min_) < 1e-6:
            min_ = 0
        if 'vmin' in kwargs:
            min_ = kwargs['vmin']
        if 'vmax' in kwargs:
            max_ = kwargs['vmax']

        if cmap_sym:
            val = max(abs(min_), max_)
            min_ = -val
            max_ = val

        # debug
        if max_ - min_ == 0:
            max_ = min_ + 1
        inc = (max_ - min_) / nlayers
        contour = np.arange(min_, max_, inc)
        cax = ax.contourf(theta, r, values, contour, extend='both', cmap=cmap, **kwargs)
        if scale:
            plt.colorbar(cax, ax=ax, format=colfmt, fraction=fraction, pad=pad)

        return cax


def main():
    '''Entry point of the ``coxmunk`` command line (see the module usage).'''
    from coxmunk.__init__ import __package__, __version__

    args = docopt(__doc__, version=__package__ + ' ' + __version__)
    print(args)

    sza = float(args['<sza>'])
    wind = float(args['<wind_speed>'])
    wind_azi = float(args['--wind_azi'])
    stats = args['--stats']
    shadow = args['--shadow']
    slope = args['--slope']
    figname = args['--figname']

    vza = np.linspace(0, 80, 41)
    azi = np.linspace(0, 360, 181)
    Nvza, Nazi = len(vza), len(azi)
    if slope:
        titles = ('$Z_{up}$', '$Z_{cr}$', '$R_f$','Pdist')
        N = 4
    else:
        titles = ('I', 'Q', 'U')
        N=4
    data = np.zeros((Nazi, Nvza, N))

    for i in range(Nvza):
        for j in range(Nazi):
            data[j, i, :] = coxmunk.sunglint(sza,vza[i],azi[j], m=1.334).sunglint(
                wind, wind_azi, stats=stats, shadow=shadow, slope=slope)

    # ------------------
    # plotting section
    # ------------------


    fig, axs = plt.subplots(nrows=2, ncols=2, subplot_kw=dict(projection='polar'), figsize=(15, 13))
    axs = axs.ravel()

    cmap_sym = True

    if slope:
        for i, title in enumerate(titles):
            cmap = cm.tools.crop_by_percent(cm.cm.balance, 20, which='both', N=None)
            if title in ('Pdist','$R_f$', 'Q', 'I'):
                cmap_sym = False

            plot().add_polplot(axs[i], vza, azi, data[..., i].T, title=title, cmap=cmap, cmap_sym=cmap_sym)
    else:
        axs[0].set_title('Sun and wind directions', pad=30)


        for i, title in enumerate(titles):
            cmap = cm.tools.crop_by_percent(cm.cm.balance, 20, which='both', N=None)
            if title == 'I':
                cmap = plt.cm.Spectral_r  #gist_stern_r
            if title in ('Pdist','$R_f$', 'Q', 'I'):
                cmap_sym = False

            plot().add_polplot(axs[i + 1], vza, azi, data[..., i].T, title=title, cmap=cmap, cmap_sym=cmap_sym)
        # I=data[...,0].T
    # Q=data[...,1].T
    # U=data[...,2].T
    # DOP = np.sqrt(Q**2+U**2)#/I
    # plot().add_polplot(axs[3], vza, azi, DOP, title='DOP', cmap=cmap)
    axs[0].scatter([0], [sza], marker='*', facecolor='orange', alpha=0.6, s=1000)
    plot().label_polplot(axs[0], yticks=[20., 40., 60., 80.],
                         ylabels=[r'$20^{\circ}$', r'$40^{\circ}$', r'$60^{\circ}$', ''])
    l_arrow = np.max(vza) * max(3, min(16, wind)) / 15

    axs[0].arrow(wind_azi * np.pi / 180, 0, 0, l_arrow, alpha=0.5, width=0.05, head_width=0.25,
                 head_length=l_arrow / 4,
                 edgecolor='black', facecolor='green', lw=1.2)
    plt.suptitle(r'Wind speed: {:.1f} m/s; direction: {:.1f} deg.'.format(wind, wind_azi))
    plt.tight_layout(rect=[0.0, 0.0, 0.99, 0.95])

    if figname:
        plt.savefig(figname, dpi=200)
    else:
        plt.show()


if __name__ == "__main__":
    main()
