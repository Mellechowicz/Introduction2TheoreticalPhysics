"""
Laboratory Class 003 — 2D Particle Ring Animation Module
========================================================
Adapted and upgraded from https://github.com/Mellechowicz/IThPh (003/run/animation.py).
"""

import itertools as it
from ctypes import Structure, c_double
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.animation as animation


class Vector2D(Structure):
    """
    A ctypes Structure representing a 2D vector (double precision),
    allowing zero-copy array passing between Python and the C library.
    """

    _fields_ = [("x", c_double), ("y", c_double)]

    def __repr__(self) -> str:
        return f"({self.x:.4f}, {self.y:.4f})"

    def __call__(self, data: np.ndarray, i: int) -> None:
        data[i, 0] = self.x
        data[i, 1] = self.y


class Animation2D:
    """
    Matplotlib FuncAnimation wrapper for visualizing N coupled 2D oscillators
    advanced by a compiled C library function `step_fn`.
    """

    def __init__(
        self,
        c_pos_arr,
        c_vel_arr,
        step_fn,
        mass_arr: np.ndarray,
        k_arr: np.ndarray,
        l0_arr: np.ndarray,
        k_rad: float,
        R0: float,
        dt: float = 0.005,
        substeps: int = 4,
        n_particles: int = 12,
    ) -> None:
        self.c_pos = c_pos_arr
        self.c_vel = c_vel_arr
        self.step_fn = step_fn
        self.mass_arr = mass_arr
        self.k_arr = k_arr
        self.l0_arr = l0_arr
        self.k_rad = k_rad
        self.R0 = R0
        self.dt = dt
        self.substeps = substeps
        self.n_particles = n_particles

        self.data = np.zeros((n_particles, 2), dtype=np.float64)
        for i in range(n_particles):
            self.c_pos[i](self.data, i)

        self.colours = it.cycle(mcolors.TABLEAU_COLORS)
        self.fig = None
        self.ax = None
        self.lines = None
        self.points = None
        self.ani = None

    def create_canvas(self, **kwargs) -> None:
        self.fig, self.ax = plt.subplots(figsize=(6.5, 6.5))
        self.ax.set_aspect("equal", adjustable="box")
        lim = 1.45 * self.R0
        kwargs.setdefault("xlim", [-lim, lim])
        kwargs.setdefault("ylim", [-lim, lim])
        kwargs.setdefault("xlabel", "x")
        kwargs.setdefault("ylabel", "y")
        kwargs.setdefault("title", f"Coupled 2D Particle Ring (N = {self.n_particles})")
        self.ax.set(**kwargs)
        self.ax.grid(True, alpha=0.3)

        if self.n_particles > 1:
            self.lines = self.ax.plot(
                np.append(self.data[:, 0], self.data[0, 0]),
                np.append(self.data[:, 1], self.data[0, 1]),
                lw=1.3,
                color="gray",
                alpha=0.8,
            )[0]

        point_colors = [clr for clr, _ in zip(self.colours, range(self.n_particles))]
        sizes = 65.0 * (self.mass_arr / np.mean(self.mass_arr))
        self.points = self.ax.scatter(
            self.data[:, 0],
            self.data[:, 1],
            c=point_colors,
            s=sizes,
            edgecolors="black",
            zorder=4,
        )

    def update_frame(self, frame: int):
        self.step_fn(
            self.c_pos,
            self.c_vel,
            self.mass_arr,
            self.k_arr,
            self.l0_arr,
            self.k_rad,
            self.R0,
            self.dt,
            self.substeps,
            self.n_particles,
        )
        for i in range(self.n_particles):
            self.c_pos[i](self.data, i)

        self.points.set_offsets(self.data)
        if self.n_particles > 1 and self.lines is not None:
            self.lines.set_xdata(np.append(self.data[:, 0], self.data[0, 0]))
            self.lines.set_ydata(np.append(self.data[:, 1], self.data[0, 1]))
        return (self.points, self.lines) if self.lines else (self.points,)

    def run_animation(self, frames: int = 200, interval: int = 25) -> None:
        self.ani = animation.FuncAnimation(
            fig=self.fig,
            func=self.update_frame,
            frames=frames,
            interval=interval,
            blit=False,
        )
        plt.show()
