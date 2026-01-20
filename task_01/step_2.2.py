"""
Usage:
    python step_2.2.py <forces_filename>
"""

import numpy as np
import matplotlib.pyplot as plt
import sys

"""
First lets look at the theoretical distribution:
$$
\vec{F}(r) = -\frac{GM(r)}{r^2}\vec{r}
$$
with 
$$
M(r) = \int_0^rdr'r'^2\rho(r') = M\frac{r^2}{(r+a)^2}
$$
"""
# Some constants
a = 0.07818240799826312 # Taken over from step 1.1
m_tot = 4622219.259 # Simple calculation
m_sun = 92.42590000
G = 1 # The way in which the data is


def M(r):
    """
    Calculates the mass distribution until radius r
    
    :param r: The radius
    """
    return m_tot*np.power(r,2)/(np.power(r+a,2)) 

def F(r):
    """
    Calculates the force on a point mass with mass m_sun at a distance r from
    center. Note that this differs from the above formula by the fact that we
    are not working with a unary mass.
    
    :param r: distance from centre.
    """
    return -G*m_sun*M(r)/np.power(r,2)



def create_comparison(forces_file, out_filename):
    """
    Creates a comparison between the force distribution between the analytical
    calculation and the numerical ones based on input force file.
    
    :param forces_file: The file containing the forces.
    :param out_filename: The name of the resulting plot.
    """
    x = np.linspace(0.001,100,100000)
    y = -F(x)

    data = np.genfromtxt(forces_file)

    dist = np.sqrt(np.power(data[:,0],2) + np.power(data[:,1],2) + np.power(data[:,2],2))
    force = np.sqrt(np.power(data[:,3],2) + np.power(data[:,4],2) + np.power(data[:,5],2))

    # Create plot which compares the force magnitudes
    f = plt.figure(figsize=(10,5))
    ax = plt.subplot(1,2,1)
    ax.scatter(dist, force,s=0.1, label="numerical")
    ax.plot(x,y, label="analytical", color="red")
    ax.set_ylabel("Force [idk]")
    ax.set_xlabel("Distance from centre [pa]")
    ax.set_title("Force vs distance")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.legend()
    ax.set_xlim(0,100)

    # Plot which compares the deviations in the angles.
    angles = np.rad2deg(np.acos(np.einsum("ij,ij -> i", data[:,[0,1,2]]/np.linalg.norm(data[:,[0,1,2]],axis=1)[:, np.newaxis], data[:,[3,4,5]]/np.linalg.norm(data[:,[3,4,5]],axis=1)[:,np.newaxis])))
    ax = plt.subplot(1,2,2)
    ax.scatter(dist, angles, s=0.1)
    ax.set_xscale("log")
    ax.set_xlim(0,100)
    ax.set_ylabel("Error in Angle [°]")
    ax.set_xlabel("Distance from centre [pa]")
    ax.set_title("Error in force direction vs distance")
    plt.tight_layout()
    plt.savefig(out_filename)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Usage:")
        print(f"python {sys.argv[0]} <forces_filename>")
        exit(1)
    
    in_filename = sys.argv[1]
    create_comparison(in_filename, ".".join(in_filename.split(".")[:-1])+"_plot.pdf")


