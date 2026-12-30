# dnora
# ![logo](https://user-images.githubusercontent.com/67804784/145466261-f50dbc27-f242-4db0-8d99-e23d0bd0dbbc.png)


Welcome to dnora version 2!


# Quick Installation 💻

To install the latest version of dnora with pip:

```shell
$ pip install dnora 
```
The tool is also compatible with WEkEO Jupyter Lab, allowing seamless integration and use. For instructions on how to install dnora in WEkEO, please refer [here](https://docs.google.com/document/d/15MKSDBaykpkUQyKRKcCPbVlzFDf7lOIMmdjbtRQhMBc/edit?usp=drive_link).

# Alternative installation 💻

```shell
$ git clone https://github.com/MET-OM/dnora.git
$ cd dnora/
$ conda config --add channels conda-forge
$ conda env create -f environment.yml
$ conda activate dnora2
$ pip install .
```
 
The latest version of the old 👴 'v1' dnora is 1.4.3, and can be installed with:

```shell
$ pip install dnora==1.4.3 
```

You can find the code of the origin dnora v1 in the branch 'v1' on GitHub. Please not that it is no longer mainained.


# What is dnora? 

dnora is a software for dynamical downscaling of wave products i.e., NORA3 wave hindcast and WW3 wave forecast from [Norwegian Meteorological Institute](https://www.met.no/) and ERA5 from [ECMWF](https://www.ecmwf.int/).

# Documentation 📚

Please  [documentation](https://dnora.readthedocs.io/en/latest/) for dnora is still ongoing, but can be found at:

Old examples for dnora-v1 on [youtube](https://youtu.be/pTmjBnsXNz8) 

# Tutorials 📜
Several examples/scripts to help you start with dnora can be found at [dnora_tutorials](https://github.com/MET-OM/dnora_tutorials)

## Local wind downscaling with WindNinja

DNORA can downscale a single wind snapshot using a separately installed
WindNinja CLI or AppImage. Install the optional Python dependencies with
`pip install -e '.[windninja]'` from the DNORA checkout.

See the [WindNinja integration guide](dnora/windninja/README.md) for
usage, implementation, and examples, and the [build and AppImage
tutorial](dnora/windninja/BUILD.md) for preparing the executable.

# Example output

Example of downscaling NORA3 using dnora/SWAN offshore Tromsø, Norway:
![dnora](https://user-images.githubusercontent.com/67804784/147151236-b9ef920c-34a2-4da0-9877-6241723eff80.gif)

Example of long-crested wave propagation at Stad, Norway, using dnora/SWASH: 
![eta](https://user-images.githubusercontent.com/67804784/160290851-ca743601-2ac7-48b5-be52-da3ec8c31e13.gif)


dnora contains the code of the function read_sms_mesh from the PyFVCOM package (distributed under the MIT License). The original code can be found at https://github.com/pwcazenave/pyfvcom

