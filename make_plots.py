import os
import io
import glob
import argparse
import pickle
import pylab
from PIL import Image
from matplotlib.ticker import FuncFormatter, MaxNLocator
from matplotlib.patches import Circle
from mpl_toolkits.axes_grid1 import make_axes_locatable

from loadmodules import *
from vector_manipulations import *
from save_sink_heatmaps import save_heatmap,save_scatter,save_stream
from profiles_plots import compute_cumulative_mass



species = ['n', 'p', '^{4}He', '^{11}B', '^{12}C', '^{13}C', '^{13}N', '^{14}N', '^{15}N', '^{15}O',
           '^{16}O', '^{17}O', '^{18}F', '^{19}Ne', '^{20}Ne', '^{21}Ne', '^{22}Ne', '^{22}Na',
           '^{23}Na', '^{23}Mg', '^{24}Mg', '^{25}Mg', '^{26}Mg', '^{25}Al', '^{26}Al',
           '^{27}Al', '^{28}Si', '^{29}Si', '^{30}Si', '^{29}P', '^{30}P', '^{31}P', '^{31}S',
           '^{32}S', '^{33}S', '^{33}Cl', '^{34}Cl', '^{35}Cl', '^{36}Ar', '^{37}Ar', '^{38}Ar',
           '^{39}Ar', '^{39}K', '^{40}Ca', '^{43}Sc', '^{44}Ti', '^{47}V', '^{48}Cr', '^{51}Mn',
           '^{52}Fe', '^{56}Fe', '^{55}Co', '^{56}Ni', '^{58}Ni', '^{59}Ni']

class UnitConversion:
    def __init__(self, unit, factor=1.0):
        self.unit = unit
        self.factor = factor

class UnitName:
    def __init__(self, name, unit):
        self.name = name
        self.unit_name = unit

basic_units = {"rho":UnitConversion(r'$g/cm^3$'), "temp":UnitConversion("K"), "vel":UnitConversion("$cm/s$"),
               "mass":UnitConversion("g"), "time":UnitConversion("s"), "length": UnitConversion("cm"),
               "vol": UnitConversion(r"$cm^3$"), "acce":UnitConversion("$cm/s^2$"), "pres":UnitConversion("Ba"),
               "force":UnitConversion("dyne"), "ka": UnitConversion((r"$cm^2 / g$")),
               "u":UnitConversion("erg"), "ang_mom": UnitConversion(r"$cm^2 / s$") ,"none": UnitConversion("")}

name_and_units = {"rho":UnitName(r'$\rho$',"rho"), "temp":UnitName("Temperature","temp"),
                  "vel":UnitName("Velocity","vel"), "sound":UnitName("c_s","vel"),
                  "mach":UnitName(r'$\mathcal{M}$', "none"), "mass":UnitName("Mass","mass"),
                  "time":UnitName("Time", "time"), "length": UnitName("Length", "length"),
                  "pos":UnitName("Position", "length"), "vol": UnitName("Volume","vol"),
                  "acce":UnitName("Acceleration", "acce"), "pres": UnitName("Pressure", "pres"),
                  "force": UnitName("Force", "force"), "ka": UnitName("Opacity", "ka"),
                  "u": UnitName("Energy","u"), "entr": UnitName("Entropy", "none")}
def add_name_and_unit(value, name, unit):
    if value not in name_and_units.keys():
        if unit not in basic_units.keys():
            basic_units[unit] = UnitConversion(unit)
        name_and_units[value] = UnitName(name, unit)

def change_snap_units(loaded_snap):
    for key in loaded_snap.data.keys():
        add_computed_value_to_name_and_unit_dict(loaded_snap, key)
        if name_and_units[key].unit_name == "none":
            continue
        print("changing units of ", key, " by a factor of ", basic_units[name_and_units[key].unit_name].factor)
        loaded_snap.data[key] *= basic_units[name_and_units[key].unit_name].factor

def copy_basic_units(old_dictionary, new_dictionary=None):
    if new_dictionary is None:
        new_dictionary = {}
    print("replacing existing dictionary")
    for key in basic_units.keys():
        new_dictionary[key] = old_dictionary[key]

    return new_dictionary

def copy_current_units():
    return copy_basic_units(basic_units)
def restore_basic_units(old_basic_units):
    copy_basic_units(old_basic_units, new_dictionary=basic_units)


def regularize_length_units(boxsize):
    if basic_units["length"].unit != "cm":
        return

    au = 1.495978707*10**13
    if basic_units["length"].factor <= 1.0/parsec or boxsize > 2 * parsec:
        basic_units["length"].factor /= parsec
        basic_units["length"].unit = r'$pc'
        print("changed length units to pc")

    elif basic_units["length"].factor <= 1.0/au or boxsize > 2 * au:
        basic_units["length"].factor /= au
        basic_units["length"].unit = r'$AU$'
        print("changed length units to AU")

    elif basic_units["length"].factor <= 1.0/rsol or boxsize > 2 * rsol:
        basic_units["length"].factor /= rsol
        basic_units["length"].unit = r'$R_\odot$'
        print("changed length units to Rsun")

def regularize_time_units(snapshot):
    if basic_units["time"].unit != "s":
        return

    if basic_units["time"].factor <= 1/yr or snapshot.time * basic_units["time"].factor > yr:
        basic_units["time"].factor /= yr
        basic_units["time"].unit = "years"
    elif basic_units["time"].factor <= 1/day or snapshot.time * basic_units["time"].factor > day:
        basic_units["time"].factor /= day
        basic_units["time"].unit = "days"
    elif basic_units["time"].factor <= 1/hour or snapshot.time * basic_units["time"].factor > hour:
        basic_units["time"].factor /= hour
        basic_units["time"].unit = "hours"


def change_unit_conversion(factor_length, factor_velocity, factor_mass):
    basic_units["rho"].factor *= (factor_mass / (factor_length ** 3))
    basic_units["length"].factor *= factor_length
    basic_units["vol"].factor *= factor_length ** 3
    basic_units["vel"].factor *= factor_velocity
    basic_units["ang_mom"].factor *= factor_velocity * factor_length
    basic_units["acce"].factor *= ((factor_velocity ** 2) / factor_length)
    basic_units["mass"].factor *= factor_mass
    basic_units["time"].factor *= (factor_length/factor_velocity)
    basic_units["pres"].factor *= ((factor_mass * factor_velocity ** 2) / (factor_length ** 3)) # mass*acc/area
    basic_units["force"].factor *= ((factor_mass * factor_velocity ** 2) / factor_length) # mass*acc
    #basic_units["entr"].factor = (basic_units["pres"].factor / (basic_units["rho"].factor ** (5.0 / 3)))
    basic_units["u"].factor *= (factor_mass * (factor_velocity ** 2))
    # TODO: convert also temperature?

def make_image_dimensions_even(filename):
    """
    Checks the saved image. If width or height is odd, it crops 1 pixel
    so FFmpeg encoding works perfectly natively.
    """
    try:
        with Image.open(filename) as img:
            w, h = img.size
            if w % 2 != 0 or h % 2 != 0:
                new_w = w - (w % 2)
                new_h = h - (h % 2)
                # Cropping 1 pixel off the edge is completely unnoticeable on a high-res plot
                img = img.crop((0, 0, new_w, new_h))
                img.save(filename)
    except Exception as e:
        print(f"Could not resize image {filename}: {e}")


def save_even_tight_fig(fig, filename, dpi=300):
    """
    Saves a matplotlib figure with bbox_inches='tight' into memory,
    ensures dimensions are even for FFmpeg, and writes to disk exactly once.
    """
    # 1. Save to a temporary memory buffer instead of the hard drive
    buf = io.BytesIO()
    fig.savefig(buf, format='png', dpi=dpi, bbox_inches='tight')
    buf.seek(0)  # Rewind the buffer to the beginning

    # 2. Open the image from memory using PIL
    with Image.open(buf) as img:
        w, h = img.size

        # 3. Check and fix odd dimensions
        if w % 2 != 0 or h % 2 != 0:
            new_w = w - (w % 2)
            new_h = h - (h % 2)
            img = img.crop((0, 0, new_w, new_h))

        # 4. Write the final perfect image to the hard drive
        img.save(filename)

def add_overlay_legend(fig):
    overlay_entries = {}

    for ax in fig.axes:
        handles, labels = ax.get_legend_handles_labels()
        overlay_entries.update(zip(labels, handles))

    if overlay_entries:
        fig.axes[0].legend(
            list(overlay_entries.values()),
            list(overlay_entries),
            loc="upper right",
            fontsize=14,
            facecolor="0.15",
            edgecolor="0.7",
            labelcolor="white",
            framealpha=0.9,
        )

def add_photosphere_overlay(loaded_snap, center, axes, photosphere_radius):
    if not isinstance(center, (list, np.ndarray)):
        center = loaded_snap.center
    current_photo_radius = photosphere_radius
        # DYNAMIC COMPUTATION: If the user passed -1, compute it for this specific snapshot
    if current_photo_radius < 0:
        print("computing photosphere according to optical depth")
            # DYNAMIC ASYMMETRIC PHOTOSPHERE COMPUTATION
        if current_photo_radius < 0:
            indgas = loaded_snap.type == 0

                # 1. Identify plot axes and the perpendicular "slice" axis
            ax_x, ax_y = axes[0], axes[1]
            ax_z = 3 - (ax_x + ax_y)  # Magic math to find the 3rd axis (0, 1, 2)

                # 2. Get coordinates relative to the center
            dx = loaded_snap.pos[indgas, ax_x] - center[ax_x]
            dy = loaded_snap.pos[indgas, ax_y] - center[ax_y]
            dz = loaded_snap.pos[indgas, ax_z] - center[ax_z]

            r_dist = np.sqrt(dx ** 2 + dy ** 2)
            phi = np.arctan2(dy, dx)  # Angle from -pi to pi

                # 3. Filter for particles close to the plot plane
                # (So dense gas high above the pole doesn't ruin the equator's calculation)
            rmax = r_dist.max()
            slice_mask = np.abs(dz) < (0.05 * rmax)  # only look at a 5% thickness slice

            r_slice = r_dist[slice_mask]
            phi_slice = phi[slice_mask]
            rho_slice = loaded_snap.rho[slice_mask]
            ka_r_slice = loaded_snap.data['ka_r'][slice_mask]

                # 4. Setup angular (azimuthal) and radial bins
            num_phi_bins = 100  # Shoot 100 rays in a circle
            num_r_bins = 300

            phi_bins = np.linspace(-np.pi, np.pi, num_phi_bins + 1)
            r_bins = np.linspace(0, rmax, num_r_bins)
            dr = r_bins[1] - r_bins[0]

            photo_x = []
            photo_y = []

                # 5. Ray-trace inwards for each of the 100 angles
            for i in range(num_phi_bins):
                wedge_mask = (phi_slice >= phi_bins[i]) & (phi_slice < phi_bins[i + 1])

                r_wedge = r_slice[wedge_mask]
                rho_wedge = rho_slice[wedge_mask]
                ka_r_wedge = ka_r_slice[wedge_mask]

                    # Sort particles in this angular wedge into radial bins
                bin_indices = np.digitize(r_wedge, r_bins)

                tau = 0.0
                photo_r = 0.0

                    # Integrate outside-in for this specific angle
                for j in range(num_r_bins - 1, 0, -1):
                    in_bin = (bin_indices == j)

                    if np.any(in_bin):
                            # Local average in this specific (r, phi) coordinate
                        mean_rho = np.mean(rho_wedge[in_bin])
                        mean_kappa = np.mean(ka_r_wedge[in_bin])

                        tau += mean_kappa * mean_rho * dr

                    if tau >= (2.0 / 3.0):
                        photo_r = r_bins[j]
                        break

                    # Convert this specific radius back to Cartesian coordinates
                mid_phi = 0.5 * (phi_bins[i] + phi_bins[i + 1])
                radius_scaled = photo_r * basic_units["length"].factor

                photo_x.append(center[ax_x] + radius_scaled * np.cos(mid_phi))
                photo_y.append(center[ax_y] + radius_scaled * np.sin(mid_phi))

                # 6. Close the loop by connecting the last point to the first point
            photo_x.append(photo_x[0])
            photo_y.append(photo_y[0])

            pylab.plot(photo_x, photo_y, color='gray', linestyle='dashed', linewidth=2.5, label="Photosphere")
            print("Plotted asymmetric photosphere contour.")

                # Set to 0 so the old perfect circle code (if still there) doesn't run on top of it
            current_photo_radius = 0

            #print(f"Dynamically computed tau=2/3 Photosphere radius: {current_photo_radius/rsol :e} Rsun")

    if current_photo_radius > 0:
            # Scale the radius to match the plot's current length unit (e.g., Rsun)
        radius_scaled = current_photo_radius * basic_units["length"].factor

            # Create the dashed circle patch
        circ = Circle((center[axes[0]], center[axes[1]]), radius_scaled,
                          fill=False, color='gray', linestyle='dashed', linewidth=2.5, label="Photosphere")
            # Add it to the plot
        pylab.gca().add_patch(circ)
        print(f"Plotted photosphere circle at radius {radius_scaled} (plot units)")

def add_roche_equipotential(donor_position, companion_position,
                           relative_velocity, donor_to_companion_mass_ratio,
                           slice_axes, slice_center, resolution=384):
    """
    Draw the critical Roche equipotential through L1.

    L1 is the inner Lagrange point between the stars.
    Positions use the current plot units.
    Scaled coordinates/distances are measured in binary separations.
    """
    separation_vector = companion_position - donor_position
    binary_separation = np.linalg.norm(separation_vector)
    direction_to_companion = separation_vector / binary_separation

    # Construct the orbital coordinate system.
    orbital_normal = np.cross(direction_to_companion, relative_velocity)
    normal_magnitude = np.linalg.norm(orbital_normal)
    relative_speed = np.linalg.norm(relative_velocity)

    if (not np.isfinite(normal_magnitude)
            or normal_magnitude <= 1e-12 * relative_speed):
        raise ValueError("Cannot determine the orbital plane")

    orbital_normal /= normal_magnitude
    orbital_tangent = np.cross(orbital_normal, direction_to_companion)

    # Normalize the total binary mass to one.
    donor_mass_fraction = (
        donor_to_companion_mass_ratio
        / (1.0 + donor_to_companion_mass_ratio)
    )
    companion_mass_fraction = 1.0 / (1.0 + donor_to_companion_mass_ratio)

    # Find L1 along the line from donor (0) to companion (1).
    lower_l1_bound, upper_l1_bound = 0.0, 1.0

    for _ in range(60):
        trial_position = (lower_l1_bound + upper_l1_bound) / 2
        potential_gradient = (
            donor_mass_fraction / trial_position**2
            - companion_mass_fraction / (1 - trial_position)**2
            - (trial_position - companion_mass_fraction)
        )
        if potential_gradient > 0:
            lower_l1_bound = trial_position
        else:
            upper_l1_bound = trial_position

    scaled_l1_distance = (lower_l1_bound + upper_l1_bound) / 2
    potential_at_l1 = (
        -donor_mass_fraction / scaled_l1_distance
        - companion_mass_fraction / (1 - scaled_l1_distance)
        - 0.5 * (scaled_l1_distance - companion_mass_fraction)**2
    )

    plot_axes = pylab.gca()
    horizontal_limits = plot_axes.get_xlim()
    vertical_limits = plot_axes.get_ylim()

    # Each closed lobe fits inside a sphere reaching from its star to L1.
    donor_bounding_radius = binary_separation * scaled_l1_distance
    companion_bounding_radius = binary_separation * (1 - scaled_l1_distance)

    lower_lobe_bounds = np.minimum(
        donor_position - donor_bounding_radius,
        companion_position - companion_bounding_radius,
    )
    upper_lobe_bounds = np.maximum(
        donor_position + donor_bounding_radius,
        companion_position + companion_bounding_radius,
    )

    # Sample only the visible region containing the lobes.
    lower_sample_bounds = np.maximum(
        lower_lobe_bounds[list(slice_axes)],
        [min(horizontal_limits), min(vertical_limits)],
    )
    upper_sample_bounds = np.minimum(
        upper_lobe_bounds[list(slice_axes)],
        [max(horizontal_limits), max(vertical_limits)],
    )
    if np.any(lower_sample_bounds >= upper_sample_bounds):
        return

    horizontal_grid, vertical_grid = np.meshgrid(
        np.linspace(lower_sample_bounds[0], upper_sample_bounds[0], resolution),
        np.linspace(lower_sample_bounds[1], upper_sample_bounds[1], resolution),
    )

    # Fix the omitted coordinate at the actual slice position.
    slice_positions = np.empty(horizontal_grid.shape + (3,))
    slice_positions[:] = slice_center
    slice_positions[..., slice_axes[0]] = horizontal_grid
    slice_positions[..., slice_axes[1]] = vertical_grid

    scaled_positions = (slice_positions - donor_position) / binary_separation
    coordinate_toward_companion = scaled_positions @ direction_to_companion
    coordinate_along_tangent = scaled_positions @ orbital_tangent
    coordinate_above_orbit = scaled_positions @ orbital_normal

    scaled_donor_distance = np.sqrt(
        coordinate_toward_companion**2
        + coordinate_along_tangent**2
        + coordinate_above_orbit**2
    )
    scaled_companion_distance = np.sqrt(
        (coordinate_toward_companion - 1)**2
        + coordinate_along_tangent**2
        + coordinate_above_orbit**2
    )

    with np.errstate(divide="ignore", invalid="ignore"):
        effective_potential = (
            -donor_mass_fraction / scaled_donor_distance
            - companion_mass_fraction / scaled_companion_distance
            - 0.5 * (
                (coordinate_toward_companion - companion_mass_fraction)**2
                + coordinate_along_tangent**2
            )
        )

    # Exclude the disconnected outer centrifugal contour.
    outside_both_lobes = (
        (scaled_donor_distance > scaled_l1_distance)
        & (scaled_companion_distance > 1 - scaled_l1_distance)
    )
    effective_potential = np.ma.masked_where(
        outside_both_lobes | ~np.isfinite(effective_potential),
        effective_potential,
    )

    if (effective_potential.count()
            and effective_potential.min() < potential_at_l1
            < effective_potential.max()):
        roche_contour = plot_axes.contour(
            horizontal_grid, vertical_grid, effective_potential,
            levels=[potential_at_l1],
            colors=["cyan"], linewidths=2,
            linestyles="solid", zorder=11,
        )
        if any(len(segment) > 1 for segment in roche_contour.allsegs[0]):
            plot_axes.plot(
                [], [], color="cyan", linewidth=2,
                label="Roche L1 contour (circular model)",
            )

    plot_axes.set_xlim(horizontal_limits)
    plot_axes.set_ylim(vertical_limits)

def add_radius_overlays(snapshot, axes, dust_radius=None, core_id=1000000000, companion_id=None, roche_mode="eggleton", center=False):
    if dust_radius is None and roche_mode == "off":
        return
    core_index = np.flatnonzero(snapshot.id == core_id)[0]
    core_pos = snapshot.pos[core_index]
    
    circles = []

    if dust_radius is not None:
        if not np.isfinite(dust_radius) or dust_radius < 0:
            raise ValueError("dust_radius must be finite and nonnegative")

        # Convert physical cm into the plot's coordinate units.
        cm_to_plot = (
            basic_units["length"].factor
            / float(snapshot.parameters["UnitLength_in_cm"])
        )
        circles.append((dust_radius * rsol * cm_to_plot,
            "gold", ":",
            rf"Dust reference: {dust_radius:g} $R_\odot$"
        ))

    
    if roche_mode != "off":
        companion_mask = (snapshot.type == 5 if companion_id is None else snapshot.id == companion_id)
        companion_index = np.flatnonzero(companion_mask)[0]
        companion_pos = snapshot.pos[companion_index]

        donor_mass = snapshot.mass[core_index] + snapshot.mass[snapshot.type == 0].sum()
        companion_mass = snapshot.mass[companion_index]
        q = donor_mass / companion_mass
        if not np.isfinite(q) or q <= 0:
            raise ValueError("roche_mass_ratio must be finite and positive")
        if roche_mode not in ("eggleton", "equipotential", "both"):
            raise ValueError("Unknown Roche plotting mode")
        
        separation = np.linalg.norm(companion_pos - core_pos)
        if not np.isfinite(separation) or separation <= 0:
            raise ValueError("Invalid core-companion separation")

        if roche_mode in ("eggleton", "both"):
            q13 = np.cbrt(q)
            radius = separation * (
                0.49 * q13**2 / (0.6 * q13**2 + np.log1p(q13))
            )
            circles.append((
                radius, "cyan", "--", "Eggleton Roche radius"
            ))

        if roche_mode in ("equipotential", "both"):
            relative_velocity = (snapshot.vel[companion_index] - snapshot.vel[core_index])
            slice_center = (center if isinstance(center, (list, np.ndarray)) else snapshot.center)
            add_roche_equipotential(core_pos, companion_pos, relative_velocity, q, axes, slice_center)

    ax = pylab.gca()
    xlim, ylim = ax.get_xlim(), ax.get_ylim()

    for radius, color, style, label in circles:
        ax.add_patch(Circle(core_pos[list(axes)], radius, fill=False, edgecolor=color, linestyle=style,
                            linewidth=2.0, zorder=10, label=label))
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)

def plot_stream(loaded_snap, value='vel', xlab='x', ylab='y', axes=[0,1], box=False, res=1024, numthreads=1, center=None,
                saving_file=None):
    if center is None:
        center = loaded_snap.center

    loaded_snap.data[value + xlab] = loaded_snap.data[value][:, axes[0]]
    loaded_snap.data[value + ylab] = loaded_snap.data[value][:, axes[1]]
    slice_velx = loaded_snap.get_Aslice(value + xlab, box=box, res=res, center=center, numthreads=numthreads)
    slice_vely = loaded_snap.get_Aslice(value + ylab, box=box, res=res, center=center, numthreads=numthreads)
    posx = slice_velx['x'][:-1]
    posy = slice_velx['y'][:-1]
    velx = pylab.transpose(slice_velx['grid'])
    vely = pylab.transpose(slice_vely['grid'])
    streamplot(posx, posy, velx, vely, density=2, color='black')
    save_stream(posx, posy, velx, vely, saving_file)
    # quiver(loaded_snap.pos[:,0],loaded_snap.pos[:,1],loaded_snap.vel[:,0], loaded_snap.vel[:,1],
    # scale=50)#*loaded_snap.parameters['BoxSize']/box[0])

def plot_single_value(loaded_snap, value='rho', cmap="hot", box=False, vrange=False,logplot=True, res=1024, numthreads=1,
                      relative_to_sink_id=None, central_id=None, center=True,plot_points=True, additional_points_size=30,
                      additional_points_shape='X', additional_points_color='w', unit_length='cm', unit_velocity="$cm/s$",
                      unit_density=r'$g/cm^3$', plot_velocities=False, plot_bfld=False,
                      newfig=True, axes=[0,1], modified_units = False, ignore_types=[], colorbar=True,
                      plot_xlabel=True, plot_ylabel=True, factor_value=1.0, units_value=None,
                      factor_axes_length=1.0, units_axes=None, shift_axes_center=False,
                      radius_overlays=False, saving_file=None,
                      contour=False, photosphere_radius=None, species_file="../species55.txt"):

    if box == False:
        box = [loaded_snap.boxsize, loaded_snap.boxsize]

    change_basic_units(loaded_snap, unit_density, unit_length, unit_velocity)
    change_value_units(value, units_value, factor_value)
    change_snap_units(loaded_snap)

    if central_id is not None:
        center = loaded_snap.pos[np.where(loaded_snap.id == central_id)][0]
        print("centralizing around id ", central_id, " at ", center)

    print("units: ")
    for val in name_and_units.values():
        print(val.name, basic_units[val.unit_name].factor)
    loaded_snap, value = calculate_label_and_value(loaded_snap, value, relative_to_sink_id, central_id=central_id,
                                                   center= center, species_file=species_file)

    print(value)

    label = extract_label(value)
    xlab = chr(ord('x') + axes[0])
    ylab = chr(ord('x') + axes[1])

    if contour:
        levels=10
        proj=False
    else:
        levels= [0.99]
        proj=False
    loaded_snap.plot_Aslice(value, logplot=logplot, colorbar=colorbar, cblabel=label, cmap=cmap, center=center, vrange=vrange,
                                  box=box, res=res, numthreads=numthreads, newfig=newfig, axes=axes,
                            minimum=min(1e-8, 0.1*vrange[0]), contour=contour, levels=levels, proj=proj)
    stream_saving_file = None
    if saving_file is not None:
        stream_saving_file = saving_file + "_stream"
    save_heatmap(axes, box, center, loaded_snap, numthreads, res, saving_file, value)

    if plot_velocities:
        plot_stream(loaded_snap, value='vel', xlab=xlab, ylab=ylab, axes=axes, box=box, res=res, numthreads=numthreads,
                    center=center, saving_file=stream_saving_file)
    elif plot_bfld:
        plot_stream(loaded_snap, value='bfld', xlab=xlab, ylab=ylab, axes=axes, box=box, res=res, numthreads=numthreads,
                    center=center)
    if plot_points:
        points = [idx for idx in range(loaded_snap.npart) if (loaded_snap.type[idx] not in ignore_types) and
                  (loaded_snap.type[idx] > 0)]
        if len(points) > 0:
            print("plotting points")
            for point in points:
                point_pos = loaded_snap.data["pos"][point]

                scatter(point_pos[axes[0]], point_pos[axes[1]], s=additional_points_size, c=additional_points_color,
                        marker=additional_points_shape, cmap=cmap, vmin=vrange[0], vmax=vrange[1])

                if loaded_snap.type[point] == 5:
                    print("plotting accretion radius of: ",
                          loaded_snap.parameters['SinkFormationRadius']*basic_units["length"].factor)
                    circ = Circle((point_pos[axes[0]], point_pos[axes[1]]),
                                  loaded_snap.parameters['SinkFormationRadius']*basic_units["length"].factor
                                  , fill=False, color='white', linestyle='dashed', linewidth=3.0, 
                                  label="Sink accretion radius")
                    print(circ)
                    gca().add_patch(circ)

                    save_scatter(axes, loaded_snap, point_pos, basic_units["length"].factor, saving_file)

    if photosphere_radius is not None:
        add_photosphere_overlay(loaded_snap, center, axes, photosphere_radius)

    if radius_overlays:
        add_radius_overlays(loaded_snap, axes, center=center, **radius_overlays)
        
    '''
    regularize_length_units(max(box))
    change_ticks(xaxis=True)
    change_ticks(xaxis=False)
    '''
    original_length_unit = basic_units["length"].unit
    format_plot_axes(factor_axes_length, shift_axes_center, units_axes)

    if plot_xlabel:
        xlabel(xlab + ' [' + basic_units["length"].unit + ']', loc="left")
    if plot_ylabel:
        ylabel(ylab + ' [' + basic_units["length"].unit + ']')

    basic_units["length"].unit = original_length_unit

def format_plot_axes(factor_axes_length: float, shift_axes_center: bool, units_axes):
    if shift_axes_center or factor_axes_length != 1.0:
        ax = pylab.gca()

        # 1. Get current viewport boundaries in original simulation units
        xlim = ax.get_xlim()
        ylim = ax.get_ylim()

        # Dynamically find the center of the plotted field of view
        x_center = sum(xlim) / 2.0 if shift_axes_center else 0.0
        y_center = sum(ylim) / 2.0 if shift_axes_center else 0.0

        # 2. Convert original boundaries to the new transformed unit space (e.g., Rsun)
        new_xmin = (xlim[0] - x_center) * factor_axes_length
        new_xmax = (xlim[1] - x_center) * factor_axes_length
        new_ymin = (ylim[0] - y_center) * factor_axes_length
        new_ymax = (ylim[1] - y_center) * factor_axes_length

        # 3. Use MaxNLocator to automatically find "nice, clean, round" intervals on the Rsun scale
        # symmetric=True forces 0 to be perfectly centered if the plot boundaries are symmetric
        locator = MaxNLocator(nbins=7, symmetric=shift_axes_center)
        new_xticks = locator.tick_values(new_xmin, new_xmax)
        new_yticks = locator.tick_values(new_ymin, new_ymax)

        # 4. Map those clean Rsun ticks back to original units, filtering out any out-of-bounds ticks
        orig_xticks = []
        for tick in new_xticks:
            orig_val = (tick / factor_axes_length) + x_center
            if min(xlim) <= orig_val <= max(xlim):
                orig_xticks.append(orig_val)

        orig_yticks = []
        for tick in new_yticks:
            orig_val = (tick / factor_axes_length) + y_center
            if min(ylim) <= orig_val <= max(ylim):
                orig_yticks.append(orig_val)

        # 5. Tell Matplotlib to place ticks at these custom locations
        ax.set_xticks(orig_xticks)
        ax.set_yticks(orig_yticks)

        # 6. Cleanly format the text, rounding off floating-point arithmetic noise (e.g., 1000.0000002 -> 1000)
        def x_formatter(x, pos):
            val = x - x_center if shift_axes_center else x
            val *= factor_axes_length
            return f"{round(val, 4):g}"

        def y_formatter(y, pos):
            val = y - y_center if shift_axes_center else y
            val *= factor_axes_length
            return f"{round(val, 4):g}"

        # Apply the clean text formatting
        ax.xaxis.set_major_formatter(FuncFormatter(x_formatter))
        ax.yaxis.set_major_formatter(FuncFormatter(y_formatter))

        # Temporarily override the length unit string for the axis labels
        if units_axes is not None:
            basic_units["length"].unit = units_axes


def change_ticks(xaxis=True):
    ticklabels = []
    if xaxis:
        ticks = xticks()
    else:
        ticks = yticks()

    for tick in ticks:
        if (tick == 0):
            ticklabels += [r'$0.0$']
        else:
            ticklabels += [r'$%.2f \cdot 10^{%d}$' % (tick * basic_units["length"].factor /
                                                       10 ** (ceil(log10(abs(tick * basic_units["length"].factor)))),
                                                       ceil(log10(abs(tick * basic_units["length"].factor))))]
    if xaxis:
        xticks(ticks, ticklabels, size=24, y=-0.1, va='baseline')
    else:
        yticks(ticks, ticklabels, size=24, ha='right')


def extract_label(value):
    label = value
    if value in name_and_units.keys():
        label = name_and_units[value].name
        if name_and_units[value].unit_name != "none":
            label += " [" + basic_units[name_and_units[value].unit_name].unit + "]"
    return label


def change_basic_units(loaded_snap, unit_density, unit_length, unit_velocity):
    convert_to_cgs = True
    if unit_velocity is not None:
        basic_units["vel"].unit = unit_velocity
        basic_units["acce"].unit = r'$' + unit_velocity + r"^2 /" + unit_length + r'$'
        basic_units["time"].unit = r'$' + unit_length + r"/" + unit_velocity + r'$'
        basic_units["ang_mom"].unit = r'$' + unit_length + r"\cdot " + unit_velocity + r'$'
        basic_units["vol"].unit = r'$' + unit_length + r'^3$'
        basic_units["length"].unit = r'$' + unit_length + r'$'

        if unit_density is not None:
            basic_units["pres"].unit = r'$' + unit_density + r"\cdot " + unit_velocity + r"^2$"
        else:
            basic_units["pres"].unit = r'$\rho_\infty \cdot ' + unit_velocity + r'^2$'

        convert_to_cgs = False
    if unit_density is not None:
        basic_units["rho"].unit = unit_density
        convert_to_cgs = False
    if convert_to_cgs and "UnitLength_in_cm" in loaded_snap.parameters.keys():
        change_unit_conversion(factor_length=float(loaded_snap.parameters["UnitLength_in_cm"]),
                               factor_velocity=float(loaded_snap.parameters["UnitVelocity_in_cm_per_s"]),
                               factor_mass=float(loaded_snap.parameters["UnitMass_in_g"]))
        print("converting to cgs units")


def change_value_units(value, units_value, factor_value):
    if factor_value is None:
        return

    if value in basic_units.keys():
        basic_units[value].factor = factor_value
        print("changing ", value, " factor to ", factor_value)
        if units_value is not None and units_value != "None":
            basic_units[value].unit = units_value
            print("changing ", value, " units to ", units_value)
    elif "size" in value and value.split("_size")[0] in basic_units.keys():
        basic_units[value.split("_size")[0]].factor = factor_value
        print("changing ", value.split("_size")[0], " factor to ", factor_value)
        if units_value is not None and units_value != "None":
            basic_units[value.split("_size")[0]].unit = units_value
            print("changing ", value.split("_size")[0], " units to ", units_value)


def get_value_at_inf(value, data):
    if value not in data:
        print("data does not have ", value)
        return None
    border_ids = np.where(data['pos'][:,0] < 1)
    n = 2
    while len(border_ids[0]) < 1:
        border_ids = np.where(data['pos'][:,0] < n)
        n += 1

    val_inf = data[value][border_ids].mean()
    print("calculated ", value, " at infinity= ", val_inf)

    return val_inf

def calculate_label_and_value(loaded_snap, value, relative_to_sink_id, central_id=None, center=None,
                              species_file=r"..\species55.txt"):
    if center is None:
        center = loaded_snap.center

    if "xnuc" in value:
        loaded_snap.data["rho" + value] = loaded_snap.rho * loaded_snap.data[value]
        value = "rho" + value
        add_name_and_unit(value, r'$\rho \left(\mathrm{' + species[int(value.split("xnuc")[-1])] + r"}\right)$", "rho")

    if value in loaded_snap.data.keys():
        if len(loaded_snap.data[value].shape) == 1:
            add_computed_value_to_name_and_unit_dict(loaded_snap, value)
            return loaded_snap, value

    if loaded_snap.computeValueGas(value) == 0:
        if len(loaded_snap.data[value].shape) == 1:
            add_computed_value_to_name_and_unit_dict(loaded_snap, value)
            return loaded_snap, value

    if value == "mean_a":
        loaded_snap.calc_mean_a(species_file)
        add_name_and_unit(value, "Mean Atomic Weight", "none")

    if value == "bfld" or value == "B":
        loaded_snap.data["B"] = np.sqrt((loaded_snap.data['bfld'] * loaded_snap.data['bfld']).sum(axis=1))
        value = "B"

    if "vel" in value:
        loaded_snap.data['vel_x'] = loaded_snap.data["vel"][:, 0]
        loaded_snap.data['vel_y'] = loaded_snap.data["vel"][:, 1]
        loaded_snap.data['vel_z'] = loaded_snap.data["vel"][:, 2]
        add_name_and_unit(value, "Velocity" + value.split('_')[-1], "vel")

    if "drag" in value:
        loaded_snap.data[value+'_x'] = loaded_snap.data["acce"] * loaded_snap.mass[:, None]
        loaded_snap.data[value+'_y'] = loaded_snap.data["acce"] * loaded_snap.mass[:, None]
        loaded_snap.data[value+'_z'] = loaded_snap.data["acce"] * loaded_snap.mass[:, None]
        loaded_snap.data["drag"] = loaded_snap.data["acce"] * loaded_snap.mass[:, None]
        if "drag" == value:
            value += "_size"
        add_name_and_unit(value, "Drag Force" + value.split('_')[-1], "force")

    if "_size" in value:
        loaded_snap.data[value] = np.sqrt((loaded_snap.data[value.split('_size')[0]] ** 2).sum(axis=1))

    if value == "cum_mass":
        loaded_snap.data["cum_mass"] = compute_cumulative_mass(loaded_snap, center)
        add_name_and_unit(value, "cumulative mass", "mass")

    if value == "gamma_d":
        if 10**9 in loaded_snap.id:
            core_pos = loaded_snap.pos[np.flatnonzero(loaded_snap.id == 10**9)[0]]
        else:
            core_pos = center
        enclosed_mass = compute_cumulative_mass(loaded_snap, core_pos)
        gas = loaded_snap.type == 0
        loaded_snap.data["gamma_d"] = ((loaded_snap.ka_r + loaded_snap.ka_s) * loaded_snap.fradr 
                                       * loaded_snap.r(center=core_pos)[gas]**2 / (G * enclosed_mass[gas] * c))

        add_name_and_unit(value, r"$\Gamma_d$", "none")

    if value=="ka_t":
        loaded_snap.data["ka_t"] = loaded_snap.ka_r + loaded_snap.ka_s
        add_name_and_unit(value, r"$\kappa_r + \kappa_s$", "ka")

    if "vort" in value:
        loaded_snap.data['vort_x'] = loaded_snap.data["vort"][:, 0]
        loaded_snap.data['vort_y'] = loaded_snap.data["vort"][:, 1]
        loaded_snap.data['vort_z'] = loaded_snap.data["vort"][:, 2]

    if value == "mach":
        loaded_snap.computeMach()

    if value == "cs" or "sound" in value:
        loaded_snap.computeMach()
        value = "sound"

    if "grap" in value:
        loaded_snap.data['grapx'] = loaded_snap.data["grap"][:, 0]
        loaded_snap.data['grapy'] = loaded_snap.data["grap"][:, 1]
        loaded_snap.data['grapz'] = loaded_snap.data["grap"][:, 2]

    if value == "grap":
        if relative_to_sink_id is None:
            loaded_snap.data['grap_size'] = np.sqrt((loaded_snap.grap ** 2).sum(axis=1))
            value = "grap_size"
        else:
            dist, r, sink_idk = calculate_sink_properties(loaded_snap, relative_to_sink_id)
            loaded_snap.data['grap_r'] = project_vector(loaded_snap.data["grap"], r)
            value = "grap_r"

    if value == "g_sink":
        dist, r, sink_idk = calculate_sink_properties(loaded_snap, relative_to_sink_id)
        loaded_snap.data['g_sink'] = G * loaded_snap.mass[sink_idk] / dist ** 2
        add_name_and_unit(value, "g_sink", "acce")

    if value == "grap_r_over_rho" and relative_to_sink_id is not None:
        loaded_snap, temp_value = calculate_label_and_value(loaded_snap, "grap", relative_to_sink_id)
        loaded_snap.data[value] = -1.0 * loaded_snap.data["grap_r"] / loaded_snap.rho
        add_name_and_unit(value, r"$\nabla P /\rho$", "acce")

    if value == "HSE" and relative_to_sink_id is not None:
        loaded_snap, temp_value = calculate_label_and_value(loaded_snap, "grap_r_over_rho", relative_to_sink_id)
        loaded_snap, temp_value = calculate_label_and_value(loaded_snap, "g_sink", relative_to_sink_id)
        loaded_snap.data["HSE"] = loaded_snap.data["grap_r_over_rho"] / loaded_snap.data["g_sink"]

    if "grav" in value:
        loaded_snap.data['gravx'] = loaded_snap.data["grav"][:, 0]
        loaded_snap.data['gravy'] = loaded_snap.data["grav"][:, 1]
        loaded_snap.data['gravz'] = loaded_snap.data["grav"][:, 2]

    if value == "grav":
        if relative_to_sink_id is None:
            loaded_snap.data['grav_size'] = np.sqrt((loaded_snap.grav ** 2).sum(axis=1))
            value = "grav_size"
        else:
            dist, r, sink_idk = calculate_sink_properties(loaded_snap, relative_to_sink_id)
            loaded_snap.data['grav_r'] = project_vector(loaded_snap.data["grav"], r)
            value = "grav_r"

    if value == "v_grav":
        loaded_snap.data[value+"_x"] = (loaded_snap.vel[np.where(loaded_snap.type == 0)] * loaded_snap.grav[:,[0,3,6]]).sum(axis=1)
        loaded_snap.data[value+"_y"] = (loaded_snap.vel[np.where(loaded_snap.type == 0)] * loaded_snap.grav[:,[1,4,7]]).sum(axis=1)
        loaded_snap.data[value+"_z"] = (loaded_snap.vel[np.where(loaded_snap.type == 0)] * loaded_snap.grav[:,[2,5,8]]).sum(axis=1)
        loaded_snap.data[value] = np.array([[loaded_snap.data[value+"_x"][i], loaded_snap.data[value+"_y"][i],
                                    loaded_snap.data[value+"_z"][i]] for i in range(loaded_snap.nparticlesall[0])])
        if relative_to_sink_id is not None:
            dist, r, sink_idk = calculate_sink_properties(loaded_snap, relative_to_sink_id)
            value = "v_grav_r"
            loaded_snap.data[value] = -1.0 * project_vector(loaded_snap.data["v_grav"], r)

    if value == "g-grap_r_over_rho":
        loaded_snap, temp_value = calculate_label_and_value(loaded_snap, "grap_r_over_rho", relative_to_sink_id)
        loaded_snap, temp_value = calculate_label_and_value(loaded_snap, "g_sink", relative_to_sink_id)
        loaded_snap.data[value] = loaded_snap.data["g_sink"] - loaded_snap.data["grap_r_over_rho"]
        add_name_and_unit(value, r"$g_{sink} - \nabla P /\rho$", "acce")

    if value == "momentum_vdot":
        loaded_snap, temp_value = calculate_label_and_value(loaded_snap, "g-grap_r_over_rho", relative_to_sink_id)
        loaded_snap, temp_value = calculate_label_and_value(loaded_snap, "v_grav", relative_to_sink_id)
        loaded_snap.data[value] = loaded_snap.data["g-grap_r_over_rho"] - loaded_snap.data["v_grav_r"]
        add_name_and_unit(value, r"$g_{sink} - \nabla P /\rho - v\cdot \nabla v$", "acce")

    if value == "entr_ratio":
        loaded_snap, temp_value = calculate_label_and_value(loaded_snap, "entr", relative_to_sink_id)
        entr_inf = get_value_at_inf("entr", loaded_snap.data)
        loaded_snap.data[value] = (loaded_snap.data["entr"] - entr_inf) / entr_inf
        add_name_and_unit(value, r"$\delta s / s_\infty$", "none")

    if value == "angular_momentum":
        ind = loaded_snap.data['type'] == 0
        if relative_to_sink_id is not None:
            dist, r, sink_idk = calculate_sink_properties(loaded_snap, relative_to_sink_id)
            rcm = loaded_snap.data['pos'][sink_idk,:]
            vcm = loaded_snap.data['vel'][sink_idk,:]
        else:
            rcm = loaded_snap.center
            vcm = np.zeros((1,3))
        print("calculating angular momentum from ", rcm, vcm)
        print((loaded_snap.pos[ind].astype(np.float64)[:, 0] - rcm[0]))
        print((loaded_snap.vel[ind].astype(np.float64)[:, 1] - vcm[0]))
        print((loaded_snap.pos[ind].astype(np.float64)[:, 0] - rcm[0])
                * (loaded_snap.vel[ind].astype(np.float64)[:, 1] - vcm[0]))
        loaded_snap.data[value] = (loaded_snap.mass[ind].astype(np.float64) * (
                (loaded_snap.pos[ind].astype(np.float64)[:, 0] - rcm[0])
                * (loaded_snap.vel[ind].astype(np.float64)[:, 1] - vcm[0]) -
                (loaded_snap.pos[ind].astype(np.float64)[:, 1] - rcm[1])
                * (loaded_snap.vel[ind].astype(np.float64)[:, 0] - vcm[1]))
                ).sum()
        add_name_and_unit(value, "Angular momentum", "ang_mom")

    return loaded_snap, value

def add_computed_value_to_name_and_unit_dict(loaded_snap, value):
    if value not in name_and_units.keys():
        name = value
        if value in loaded_snap.hdf5_name_conversion.keys():
            name = loaded_snap.hdf5_name_conversion.keys()
        add_name_and_unit(value, name, "none")
        print("added ", value, " into the name and units dictionary with no units")


def calculate_sink_properties(loaded_snap, relative_to_sink_id):
    sink_idk = get_sink_idk(loaded_snap, relative_to_sink_id)
    sink_pos = loaded_snap.pos[sink_idk]
    r = loaded_snap.pos[np.where(loaded_snap.type == 0)] - sink_pos
    dist = np.sqrt((r * r).sum(axis=1))
    return dist, r, sink_idk

def get_sink_idk(loaded_snap, relative_to_sink_id):
    sink_idks = np.where(loaded_snap.type == 5)
    sink_idk = sink_idks[0][relative_to_sink_id]
    print("doing for sink particle")
    return sink_idk


def get_single_value(value,index=0):
    if value is None or value == False or value == True:
        return value

    if len(value) > index:
        return value[index]

    return value[0]

def get_snapshot_number_list(snapshotDir="outupt", snapshotName="snapshot_", firstSnap=0, lastSnap=-1, skipSteps=1):
    snapshots = glob.glob(snapshotDir + '/./' + snapshotName + '*.hdf5')
    snapshots.sort(key=lambda st: int(st.split(snapshotName)[1].split(".")[0]))
    sorted(snapshots)
    print("found snapshots: ", snapshots[0], " to ", snapshots[-1])
    maxSnap = int((snapshots[-1].split('snapshot_')[-1]).split('.hdf5')[0])
    if lastSnap == -1:
        lastSnap = maxSnap
    else:
        lastSnap = min(lastSnap, maxSnap)
    print("doing from snapshot ", firstSnap, " to snapshot ", lastSnap)

    if firstSnap > lastSnap:
        print("cannot do firstSnap > lastSnap")
        return []

    return range(firstSnap, lastSnap+1, skipSteps)


def plot_single_value_evolutions(value=['rho'], snapshotDir="output", plottingDir="plots", firstSnap=0, lastSnap=-1,
                                 skipSteps=1, box=False,
                                 vrange=False, cmap=["hot"], logplot=True, res=1024, numthreads=1, center=True,
                                 relative_to_sink_id=None,
                                 central_id=None, plot_points=True,
                                 additional_points_size=30, additional_points_shape='X', additional_points_color='w',
                                 units_length='cm',
                                 units_velocity="$cm/s$", units_density=r'$g/cm^3$', plot_velocities=False,
                                 plot_bfld=False,
                                 axes_array=[[0, 1]], ignore_types=[], horizontal=True, relative_to_motion=False,
                                 snapshots_list=None, radius_overlays=False,
                                 species_file="../species55.txt", lazy_load=True):
    if not os.path.exists(plottingDir):
        os.mkdir(plottingDir)

    convert_to_cgs = False
    if units_velocity is None and units_density is None:
        convert_to_cgs = True
    modified_units = False

    if snapshots_list is None:
        snapshots_list = get_snapshot_number_list(snapshotDir, "snapshot_", firstSnap, lastSnap, skipSteps)
    num_figures = len(snapshots_list)

    for index, val in enumerate(value):
        print(val)

        rcParams.update({'font.size': 40, 'font.family': 'Serif', 'axes.formatter.useoffset': True, 'axes.formatter.use_mathtext': True})
        rcParams['text.usetex'] = False

        # sharey=True automatically hides the inner Y-axis tick labels
        if horizontal:
            fig, axes = pylab.subplots(1, num_figures, figsize=(num_figures * 15, 17), sharey=True)
        else:
            fig, axes = pylab.subplots(num_figures, 1, figsize=(15, num_figures * 17), sharex=True)

        if num_figures == 1:
            axes = [axes]

        curr_cmap = cmap[index % len(cmap)]

        for snap_i, snap in enumerate(snapshots_list):
            print("doing snapshot ", snap)
            curr_ax = axes[snap_i]
            pylab.sca(curr_ax)

            loaded_snap = gadget_readsnap(snap, snapshotDir,
                                          loadonlytype=[t for t in range(6) if t not in ignore_types],
                                          lazy_load=lazy_load)

            old_basic_units = copy_current_units()
            print("curr snapshot: ", snap_i + 1)

            # Force both X and Y labels to ONLY plot on the leftmost (0th) subplot
            is_leftmost = (snap_i == 0)

            plot_single_value(loaded_snap, value=val, cmap=curr_cmap, box=get_single_value(box, index),
                              vrange=get_single_value(vrange, index), logplot=get_single_value(logplot, index),
                              res=res,
                              numthreads=numthreads, center=get_single_value(center, index),
                              relative_to_sink_id=get_single_value(relative_to_sink_id, index),
                              central_id=get_single_value(central_id, index), plot_points=plot_points,
                              additional_points_size=additional_points_size,
                              additional_points_shape=additional_points_shape,
                              additional_points_color=additional_points_color, unit_length=units_length,
                              unit_velocity=units_velocity, unit_density=units_density,
                              plot_velocities=plot_velocities, plot_bfld=plot_bfld, newfig=False,
                              axes=get_single_value(axes_array, index), ignore_types=ignore_types, colorbar=False,
                              radius_overlays=radius_overlays,
                              plot_xlabel=is_leftmost,
                              plot_ylabel=is_leftmost,
                              species_file=species_file)

            regularize_time_units(loaded_snap)
            curr_ax.set_title('{:.3g}'.format(loaded_snap.time * basic_units["time"].factor) +
                              " [" + basic_units["time"].unit + "]", fontsize='70', loc='right')
            restore_basic_units(old_basic_units)

            del loaded_snap
            import gc
            gc.collect()

            # Double check: explicitly remove the string labels from inner axes just in case `plot_single_value` forced them
            if horizontal==True:
                if snap_i > 0:
                    curr_ax.set_axis_off()
            else:
                if snap_i < num_figures - 1:
                    curr_ax.set_axis_off()

        rcParams.update({'font.size': 70, 'font.family': 'Serif', 'axes.formatter.useoffset': False, 'axes.formatter.use_mathtext': True})

        # Added a wspace/hspace of 0.05 so they aren't touching perfectly (reduces tightness)
        if horizontal:
            fig.subplots_adjust(bottom=0.1, top=0.9, left=0.1, right=0.9, wspace=0.01)
        else:
            fig.subplots_adjust(bottom=0.1, top=0.9, left=0.1, right=0.9, hspace=0.01)


        if "xnuc" in val:
            val_name = "rho" + val
        else:
            val_name = val

        # Extract the drawn image/mesh to pass to the colorbar so ranges/colors match exactly
        mappable = None
        if axes[-1].collections:
            mappable = axes[-1].collections[0]  # Matches pcolormesh/contourf
        elif axes[-1].images:
            mappable = axes[-1].images[0]  # Matches imshow

        if mappable is not None:
            # THE FIX: inset_axes links the colorbar's height strictly to the drawn plot's height.
            # Dimensions are [x0, y0, width, height] relative to the last subplot.
            # x0=1.03 means "start 3% to the right of the plot boundary". height=1.0 means "100% of the plot's height"
            cax = axes[-1].inset_axes([1.03, 0.0, 0.05, 1.0])
            cbar = fig.colorbar(mappable, cax=cax)
            cbar.set_label(name_and_units[val_name].name + " [" + basic_units[name_and_units[val_name].unit_name].unit
                           + "]", labelpad=20)
        else:
            print("Warning: Could not extract mappable from the plot to generate colorbar.")

        filename = plottingDir + "/Aslice_" + val_name + "_" + "_".join([str(s) for s in snapshots_list]) + ".png"
        print("saving to: ", filename)
        add_overlay_legend(fig)
        save_even_tight_fig(pylab.gcf(), filename, dpi=300)
        print("saved fig")
        pylab.close('all')
        modified_units = True


def plot_range(value=['rho'], snapshotDir="output", plottingDir="plots", firstSnap=0, lastSnap=-1, skipSteps=1,
               box=False,
               vrange=False, cmap=["hot"], logplot=True, res=1024, numthreads=1, center=True, relative_to_sink_id=None,
               central_id=None, plot_points=True,
               additional_points_size=30, additional_points_shape='X', additional_points_color='w', units_length='cm',
               units_velocity="$cm/s$", units_density=r'$g/cm^3$', plot_velocities=False, plot_bfld=False,
               axes_array=[[0, 1]], ignore_types=[], per_value_evolution=False, relative_to_motion=False,
               factor_value=[1.0], units_value=[None], factor_axes_length=[1.0], units_axes=[None], shift_axes_center=False,
               contour=False, photosphere_radius=None, radius_overlays=False, snapshots_list=None,
               species_file="../species55.txt"
               , lazy_load=True):
    if per_value_evolution:
        return plot_single_value_evolutions(value, snapshotDir, plottingDir, firstSnap, lastSnap, skipSteps, box,
                                            vrange, cmap, logplot, res, numthreads, center, relative_to_sink_id,
                                            central_id,
                                            plot_points,
                                            additional_points_size, additional_points_shape, additional_points_color,
                                            units_length,
                                            units_velocity, units_density, plot_velocities, plot_bfld,
                                            axes_array, ignore_types, snapshots_list=snapshots_list,
                                            lazy_load=lazy_load, radius_overlays=radius_overlays,
                                            species_file=species_file)

    if not os.path.exists(plottingDir):
        os.mkdir(plottingDir)

    convert_to_cgs = False
    if units_velocity is None and units_density is None:
        convert_to_cgs = True
    modified_units = False

    curr_cmap = cmap[0]
    for snap in get_snapshot_number_list(snapshotDir, "snapshot_", firstSnap, lastSnap, skipSteps):
        print("doing snapshot ", snap)
        loaded_snap = gadget_readsnap(snap, snapshotDir, lazy_load=lazy_load)

        if len(value) == 1:
            val = value[0]
            print(val)
            # Create explicit figure and axis to reliably attach colorbar
            fig, ax = pylab.subplots(figsize=(15, 12))
            pylab.sca(ax)

            old_basic_units = copy_current_units()

            # Note: colorbar=False and newfig=False are passed here!
            plot_single_value(loaded_snap, value=val, cmap=curr_cmap, box=get_single_value(box),
                              vrange=get_single_value(vrange), logplot=get_single_value(logplot), res=res,
                              numthreads=numthreads, center=get_single_value(center),
                              relative_to_sink_id=get_single_value(relative_to_sink_id),
                              central_id=get_single_value(central_id), plot_points=plot_points,
                              additional_points_size=additional_points_size,
                              additional_points_shape=additional_points_shape,
                              additional_points_color=additional_points_color, unit_length=units_length,
                              unit_velocity=units_velocity, unit_density=units_density,
                              plot_velocities=plot_velocities, plot_bfld=plot_bfld, axes=get_single_value(axes_array),
                              modified_units=modified_units, ignore_types=ignore_types,
                              factor_value=factor_value[0], units_value=units_value[0],
                              factor_axes_length=factor_axes_length[0], units_axes=units_axes[0], 
                              shift_axes_center=shift_axes_center,
                              contour=contour, photosphere_radius=photosphere_radius,
                              radius_overlays=radius_overlays,
                              species_file=species_file, colorbar=False, newfig=False)

            regularize_time_units(loaded_snap)
            ax.set_title('time : {:.2g}'.format(loaded_snap.time * basic_units["time"].factor) +
                         " [" + basic_units["time"].unit + "]")
            restore_basic_units(old_basic_units)

            # --- INSET COLORBAR LOGIC FOR SINGLE PLOT ---
            mappable = None
            if ax.collections:
                mappable = ax.collections[0]
            elif ax.images:
                mappable = ax.images[0]

            if mappable is not None:
                cax = ax.inset_axes([1.03, 0.0, 0.05, 1.0])
                cbar = fig.colorbar(mappable, cax=cax)
                val_name = "rho" + val if "xnuc" in val else val
                cbar.set_label(extract_label(val_name), labelpad=20)

            filename = plottingDir + "/Aslice_" + val + "_{0}.png".format(snap)
            print("saving to: ", filename)
            add_overlay_legend(fig)
            save_even_tight_fig(pylab.gcf(), filename, dpi=300)
            print("saved fig")

        else:
            # Safe grid calculation
            ncols = 2 if len(value) > 1 else 1
            nrows = int(np.ceil(len(value) / float(ncols)))

            fig = pylab.figure(figsize=(15 * ncols, 12 * nrows))
            # Increased wspace slightly so the colorbar and the next row's Y-label don't collide
            fig.subplots_adjust(hspace=0.3, wspace=0.55)
            rcParams.update({'font.size': 30, 'font.family': 'Serif', 'axes.formatter.use_mathtext': True})
            rcParams['text.usetex'] = False

            old_basic_units = copy_current_units()
            for index, val in enumerate(value):
                curr_ax = fig.add_subplot(nrows, ncols, index + 1)
                pylab.sca(curr_ax)

                curr_cmap = cmap[index % len(cmap)]

                # Note: colorbar=False is passed here!
                plot_single_value(loaded_snap, value=val, cmap=curr_cmap, box=get_single_value(box, index),
                                  vrange=get_single_value(vrange, index), logplot=get_single_value(logplot, index),
                                  res=res,
                                  numthreads=numthreads, center=get_single_value(center, index),
                                  relative_to_sink_id=get_single_value(relative_to_sink_id, index),
                                  central_id=get_single_value(central_id, index), plot_points=plot_points,
                                  additional_points_size=additional_points_size,
                                  additional_points_shape=additional_points_shape,
                                  additional_points_color=additional_points_color, unit_length=units_length,
                                  unit_velocity=units_velocity, unit_density=units_density,
                                  plot_velocities=plot_velocities, plot_bfld=plot_bfld, newfig=False,
                                  axes=get_single_value(axes_array, index), ignore_types=ignore_types,
                                  factor_value=factor_value[index % len(units_value)],
                                  units_value=units_value[index % len(units_value)],
                                  factor_axes_length=factor_axes_length[index % len(factor_axes_length)],
                                  units_axes=units_axes[index % len(units_axes)],
                                  shift_axes_center=shift_axes_center,
                                  contour=contour, photosphere_radius=photosphere_radius,
                                  radius_overlays=radius_overlays,
                                  species_file=species_file, colorbar=False)

                # --- INSET COLORBAR LOGIC PER SUBPLOT ---
                mappable = None
                if curr_ax.collections:
                    mappable = curr_ax.collections[0]
                elif curr_ax.images:
                    mappable = curr_ax.images[0]

                if mappable is not None:
                    cax = curr_ax.inset_axes([1.03, 0.0, 0.05, 1.0])
                    cbar = fig.colorbar(mappable, cax=cax)
                    val_name = "rho" + val if "xnuc" in val else val
                    # Your script already has extract_label, which perfectly formats the name/units
                    cbar.set_label(extract_label(val_name), labelpad=20)

                if index < len(value) - 1:
                    restore_basic_units(old_basic_units)
                rcParams.update({'font.size': 30, 'font.family': 'Serif', 'axes.formatter.use_mathtext': True})
                rcParams['text.usetex'] = False

            regularize_time_units(loaded_snap)
            pylab.suptitle('time : {:.2g}'.format(loaded_snap.time * basic_units["time"].factor) +
                           " [" + basic_units["time"].unit + "]", fontsize='x-large')
            restore_basic_units(old_basic_units)
            rcParams.update({'font.size': 30, 'font.family': 'Serif', 'axes.formatter.use_mathtext': True})
            rcParams['text.usetex'] = False

            filename = plottingDir + "/Aslice_" + "_".join(value) + "_{0}.png".format(snap)
            print("saving to: ", filename)
            add_overlay_legend(fig)
            save_even_tight_fig(pylab.gcf(), filename, dpi=300)
            print("saved fig")

        pylab.close('all')
        modified_units = True


def InitParser():
    parser = argparse.ArgumentParser(description='')
    parser.add_argument('--beginStep', type=int,  help='first step', default=0)
    parser.add_argument('--lastStep', type=int,  help='last step', default=-1)
    parser.add_argument('--skipStep', type=int, help='number of steps to skip', default=1)
    parser.add_argument('--source_dir', type=str,  help='path to snapshot files directory', default= sys.argv[0])
    parser.add_argument('--saving_dir', type=str,  help='path to output directory', default= "plots")
    parser.add_argument('--value', nargs='+', type=str,  help='value to be plotted', default= ["rho"])
    parser.add_argument('--cmap', nargs='+', type=str,  help='cmap for each subplot', default= ["hot"])
    parser.add_argument('--axes0', nargs='+', type=int,  help='horizonal axes to plot in', default= None)
    parser.add_argument('--axes1', nargs='+', type=int,  help='vertical axes to plot in', default= None)
    parser.add_argument('--vmin', type=float,  nargs='+', help='minimal range plotting', default=None)
    parser.add_argument('--vmax', type=float,  nargs='+', help='maximum range plotting', default=None)
    parser.add_argument('--boxsize', type=float,  nargs='+', help='boxsize', default=None)
    parser.add_argument('--logplot', nargs='+', type=lambda x: (str(x).lower() in ['true', '1', 'yes']),  help='logplot',
                        default=[True])
    parser.add_argument('--res', type=int, help='plotting resolution', default=1024)
    parser.add_argument('--numthreads', type=int, help='threads for plotting', default=1)
    parser.add_argument('--center_x', nargs='+', type=float, help='point on x axis to be the center of the plot', default=None)
    parser.add_argument('--center_y', nargs='+', type=float, help='point on y axis to be the center of the plot', default=None)
    parser.add_argument('--center_z', nargs='+', type=float, help='point on z axis to be the center of the plot', default=0)
    parser.add_argument('--relative_to_sink_id', nargs='+', type=int,  help='id of sink particle to use as a reference point', default= None)
    parser.add_argument('--relative_to_id', nargs='+', type=int,  help='id of centeral particle', default= None)
    parser.add_argument('--plot_per_value_evolution', type=lambda x: (str(x).lower() in ['true', '1', 'yes']),
                        help='should plot value evolution figure from the different snapshot of each value?',
                        default=False)
    parser.add_argument('--plot_points', type=lambda x: (str(x).lower() in ['true', '1', 'yes']),  help='should plot other than gas?',
                        default=True)
    parser.add_argument('--ignore_types', nargs='+', type=int,  help='particle types to ignore', default=[])
    parser.add_argument('--plot_velocities', type=lambda x: (str(x).lower() in ['true', '1', 'yes']),  help='plot velocity field',
                        default=False)
    parser.add_argument('--plot_bfld', type=lambda x: (str(x).lower() in ['true', '1', 'yes']),  help='plot magnetic field stream',
                        default=False)
    parser.add_argument('--additional_points_size', type=float,  help='point sizes in plot', default = 30)
    parser.add_argument('--additional_points_shape', type=str,  help='point shapes in plot', default= "X")
    parser.add_argument('--additional_points_color', type=str,  help='point colors in plot', default= "w")
    parser.add_argument('--units_length', type=str,  help='name of the length units', default= "cm")
    parser.add_argument('--units_velocity', type=str,  help='name of the velocity units default is cgs', default= None)
    parser.add_argument('--units_density', type=str,  help='name of the density units default is cgs', default= None)
    parser.add_argument('--factor_mass', type=float,  help='multiply mass unit by this factor', default=1.0)
    parser.add_argument('--factor_length', type=float,  help='multiply length unit by this factor', default=1.0)
    parser.add_argument('--factor_velocity', type=float,  help='multiply velocity unit by this factor', default=1.0)
    parser.add_argument('--factor_value', nargs='+', type=float,  help='multiply value unit by this factor', default=[None])
    parser.add_argument('--units_value', nargs='+', type=str,  help='name of the value units', default=[None])
    parser.add_argument('--units_axes', nargs='+', type=str,  help='name of the axes units', default=[None])
    parser.add_argument('--factor_axes_length', nargs='+', type=float,
                        help='multiply axes unit by this factor according to the legnth units of the plot', default=[1.0])
    parser.add_argument('--shift_axes_center', type=lambda x: (str(x).lower() in ['true', '1', 'yes']),
                        help='put plot center at 0', default=False)
    parser.add_argument('--plot_contours', type=lambda x: (str(x).lower() in ['true', '1', 'yes']),
                        help='should plot contours?',
                        default=False)
    parser.add_argument('--photosphere_radius', type=float,
                        help='radius of the photosphere in cm (or -1 to compute dynamically) None to not plot it', default=None)
    parser.add_argument("--dust_radius", type=float, default=None, help="Dust reference radius in solar radii")
    parser.add_argument("--roche_mode", choices=["off", "eggleton", "equipotential", "both"], default="off", 
                        help="Roche overlay representation")
    parser.add_argument("--overlay_core_id", type=int, default=1000000000)
    parser.add_argument("--overlay_companion_id", type=int, default=None, help="Default: select the unique type-5 particle")
    parser.add_argument('--snapshot_list', nargs='+', type=int,  help='list of snapshots to plot for '
                                                                      '(currently only for evolution)', default=[None])
    parser.add_argument('--species_file', type=str,  help='path to species file used in the simulation',
                        default= "../species55.txt")
    parser.add_argument('--lazy_load', type=lambda x: (str(x).lower() in ['true', '1', 'yes']),
                        help='load data only on demand to save memory',  default=[True])
    return parser


if __name__ == "__main__":
    for arg in sys.argv:
        print(arg)

    for i, arg in enumerate(sys.argv):
        if arg.startswith('-') and len(arg) > 1 and arg[1].isdigit():
            sys.argv[i] = ' ' + arg

    print(len(sys.argv))
    parser = InitParser()
    args = parser.parse_args()
    box = False
    if args.boxsize is not None:
        box = [[args.boxsize[i], args.boxsize[i], args.boxsize[i]] for i in range(len(args.boxsize))]

    vrange = False
    if args.vmin is not None and args.vmax is not None:
        vrange = [[args.vmin[i], args.vmax[i]] for i in range(len(args.vmin))]

    center = False
    if args.center_x is not None and args.center_y is not None and args.center_y is not None:
        center = [[args.center_x[i], args.center_y[i],args.center_z[i]]  for i in range(len(args.center_x))]

    axes_array = [[0,1]]
    if args.axes0 is not None and args.axes1 is not None:
        axes_array = [[args.axes0[i],args.axes1[i]] for i in range(len(args.axes0))]

    if args.snapshot_list[0] is None:
        snapshots_list = None
    else:
        snapshots_list = args.snapshot_list

    radius_overlays = dict(dust_radius=args.dust_radius, roche_mode=args.roche_mode, 
                           core_id=args.overlay_core_id, companion_id=args.overlay_companion_id)
    
    change_unit_conversion(args.factor_length, args.factor_velocity, args.factor_mass)
    #TODO: add conversion to temperature

    plot_range(args.value, args.source_dir, args.saving_dir, args.beginStep, args.lastStep, args.skipStep, box=box,
               vrange=vrange, logplot=args.logplot, cmap=args.cmap, res=args.res, numthreads= args.numthreads, center=center,
               relative_to_sink_id=args.relative_to_sink_id, central_id=args.relative_to_id,
               plot_points=args.plot_points, additional_points_size=args.additional_points_size,
               additional_points_shape=args.additional_points_shape,
               additional_points_color=args.additional_points_color,
               units_length=args.units_length, units_velocity=args.units_velocity, units_density= args.units_density,
               plot_velocities=args.plot_velocities, plot_bfld= args.plot_bfld, axes_array=axes_array,
               ignore_types=args.ignore_types, per_value_evolution=args.plot_per_value_evolution,
               factor_value=args.factor_value, units_value=args.units_value,
               factor_axes_length=args.factor_axes_length, units_axes=args.units_axes,
               shift_axes_center=args.shift_axes_center, contour=args.plot_contours,
               photosphere_radius=args.photosphere_radius, radius_overlays=radius_overlays,
               snapshots_list=snapshots_list, species_file=args.species_file, lazy_load=args.lazy_load)
