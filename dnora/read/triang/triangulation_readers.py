from copy import copy
from functools import reduce
from .fvgrid import read_sms_mesh
import meshio

from typing import Iterable
import numpy as np
from dnora.type_manager.data_sources import DataSource
import xarray as xr
from dnora.read.abstract_readers import DataReader


class SmsReader(DataReader):
    def __call__(
        self,
        filename: str,
        utm: tuple[int, str] = (33, "W"),
        nodestring_subset: Iterable = None,
    ) -> tuple:
        """
        Parameters
        ----------
        nodestring_subset : 0-based indices of individual nodestrings to include
            as open boundary nodes, as ordered in the .2dm file.
            Default: include all

        The read_sms_mesh-function is taken directly from the PyFVCOM package
        https://github.com/pwcazenave/pyfvcom"""
        self.filename = filename
        self.umt = utm
        tri, nodes, X, Y, Z, types, nodeStrings = read_sms_mesh(
            self.filename, nodestrings=True
        )
        # lat, lon = utm.to_latlon(X, Y, utm[0], zone_letter=utm[1], strict=False)

        if nodestring_subset is not None:
            nodeStrings = [nodeStrings[i] for i in nodestring_subset]
        nodeStrings = reduce(lambda x, y: x + y, nodeStrings)

        return (
            tri,
            {"x": X, "y": Y},
            nodeStrings,
            utm[0],
            utm[1],
        )

    def __str__(self):
        return f"Reading triangular grid from SMS-file {self.filename} assuming UTM {self.utm}"


class MshReader(DataReader):
    def __call__(
        self,
        source: DataSource,
        folder: str,
        filename: str = None,
        utm: tuple[int, str] = (None, None),
    ) -> tuple:
        self.filename = filename
        mesh = meshio.read(self.filename)
        nodeStrings = []
        for cell in mesh.cells:
            if cell.type == "vertex":  # Boundary points
                nodeStrings = cell.data[:, 0]
            elif cell.type == "triangle":
                tri = cell.data

        x = mesh.points[:, 0]
        y = mesh.points[:, 1]
        # Z = mesh.points[:,2]

        # types = None  # This is not used in DNORA and I have no idea what it is
        # nodes = np.array((range(len(mesh.points[:, 0]))))

        if utm[0] is None:
            coord_dict = {"lon": x, "lat": y}
        else:
            coord_dict = {"x": x, "y": y}

        return (
            tri,
            coord_dict,
            nodeStrings,
            utm[0],
            utm[1],
        )

    def __str__(self):
        return f"Reading triangular grid from Msh-file {self.filename}."

class TxtReader(DataReader):
    def __call__(
        self,
        source: DataSource,
        folder: str,
        filename: str,
        boundary_filename: str,
        utm: tuple[int, str] = (None, None),
    ) -> tuple:
        self.filename = filename
        with open(filename,'r') as f:
            n_of_nodes = int(f.readline())
            x,y = np.full(n_of_nodes, np.nan), np.full(n_of_nodes, np.nan)
            for n in range(n_of_nodes):
                line = f.readline()
                xi, yi = line.split(' ')
                x[n] = float(xi)
                y[n] = float(yi)

            n_of_triangles = int(f.readline())
            tri = np.full((n_of_triangles, 3), -1).astype(int)
            for n in range(n_of_triangles):
                line = f.readline()
                t0, t1, t2 = line.split(' ')
                tri[n,0] = int(t0)
                tri[n,1] = int(t2) # Flip rotation
                tri[n,2] = int(t1)
            if np.min(tri) == 1:
                tri = tri -1
        if utm[0] is None:
            coord_dict = {"lon": x, "lat": y}
        else:
            coord_dict = {"x": x, "y": y}
        edges = []
        if boundary_filename is not None:
            with open(boundary_filename,'r') as f:
                line = f.readline()
                while line:
                    edges.append(int(line))
                    line = f.readline()
        
        return (
            tri,
            coord_dict,
            edges,
            utm[0],
            utm[1],
        )

    def __str__(self):
        return f"Reading triangular grid from Msh-file {self.filename}."