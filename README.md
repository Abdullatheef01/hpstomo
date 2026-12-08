# hpstomo

[![CI](https://github.com/ttlbarros/hpstomo/actions/workflows/ci.yml/badge.svg)](https://github.com/ttlbarros/hpstomo/actions/workflows/ci.yml) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24977036.svg)](https://doi.org/10.5281/zenodo.24977036)

## Table of contents
1. [Overview](#overview)
2. [Compilation](#comp)
3. [Execution](#exec)
4. [Parameter configuration](#config)
5. [Outputs](#outputs)
6. [Example](#example)
7. [Citation](#cite)
8. [License](#lic)
9. [References](#refs) 

<div id='overview'/>

## 1. Overview 

The main functionality of *hpstomo* is to provide an acoustic velocity macro model of Earth's subsurface by evaluating the stereotomography algorithm from a collection of inputs. 
Stereotomography is a tomographic method, formulated as an inverse problem, employed to obtain a given model from data observations.

More information regarding theorectical aspects of stereotomography can be found in:

- T. Barros, Contributions to the initialization of seismic slope tomography. Unicamp. PhD Thesis. DOI: https://doi.org/10.47749/T/UNICAMP.2018.993689
- T. Barros, R. Lopes, H. Chauris, Towards a more robust input for
stereotomography, Geophysical Prospecting 70 (3) (2022) 502–524. DOI: https://doi.org/10.1111/1365-2478.13181
- Massive parallelization and scalability analysis of seismic stereotomography based on MPI+OpenMP hybrid programming model. Available on https://doi.org/10.21203/rs.3.rs-4688254/v1

In summary, to run *hpstomo* the user must provide three input files in binary format: 

1. One file that contains the picked data, called *picksfile.bin*. 
2. One file that contains the initial values of the scatterer points, called *modelfile.bin*. 
3. One file that contains all the initial values of the in-depth velocity model, called *vel_in.bin*. 

The execution of *hpstomo* is controlled by a configuration file in ASCII format, called *config.par*, with all the parameter values necessary to properly run stereotomography. 

The output of *hpstomo* is a velocity model estimated by the code, provided in the binary format file *v_out.bin*. 

<div id='comp'/>

## 2. Compilation 

The code has been exclusively tested with the the *mpif90* compiler, present in the *OpenMPI* API. Therefore, there is no guarantee of proper functionality when compiling
the code with alternative compilers. 

Compilation of the code is facilitated through a *Makefile* that utilizes the GNU make. This *Makefile* offers support for three distinct commands.

- ``make all``: This command compiles the code and produces the executable file named *module*.
- ``make clean``: This command deletes all auxiliary files generated during the compilation process while preserving the executable file. 
- ``make veryclean``: This command deletes both the auxiliary files generated during the compilation process and the executable file.

<div id='exec'/>

## 3. Execution 

After the compilation process, *hpstomo* must be executed in a terminal window, setting the proper value for the number of threads in distributed memory environments, \<ncores\>, by the following command line:

```sh
mpirun -np <ncores> ./module input=config.par
```
Please note that the user must set *input=config.par* to provide the parameters configuration file to *hpstomo*. If the user decides to employ a different name for the configuration file, it is sufficient to modify the file name following the *input* command, for proper execution.

<div id='config'/>

## 4. Parameter configuration

The operation of *hpstomo* is governed by a set of configuration parameters, which are specified in the file named *config.par*. The comprehensive list of these parameters is provided as follows.

| <span> | | | |
|--------------------|------------------|----------------------|----------------------|
| 1. npicks_r        | 12. lambda       | 23. t_down           | 34. L_z              |
| 2. nz              | 13. sigmaX       | 24. t_up             | 35. L_x              |
| 3. nx              | 14. sigmaZ       | 25. theta_down       | 36. indata_dir       |
| 4. dz              | 15. sigmaPx      | 26. theta_up         | 37. infile           |
| 5. dx              | 16. sigmaPz      | 27. flag_reg         | 38. picksfile_r      |
| 6. dg1             | 17. sigmaT       | 28. flag_eqmodel     | 39. modelfile_r      |
| 7. dg2             | 18. factr        | 29. flag_loc         | 40. outdata_dir      |
| 8. dt              | 19. pgtol        | 30. flag_joint       |                      |
| 9. iter_max_loc    | 20. flag_bounded | 31. flag_debug_files |                      |
| 10. iter_max_joint | 21. v_down       | 32. v0               |                      |
| 11. h              | 22. v_up         | 33. flag_smooth_grad |                      |
| <span> | | | |

The respective descriptions and default values of the input parameters are provided subsequently.

1. `npicks_r`: Total number of picked points that form the picked data vector. Type: integer. Default value: 0.

2. `nz`:  Number of points of the input velocity model provided in the file *vin.bin*, in $z$ dimension (depth). Type: integer. Default value: 171.

3. `nx`: Number of points of the input velocity model provided in the file *vin.bin*, in $x$ dimension. Type: integer. Default value: 331.

4. `dz`: Sampling spacing, in kilometers, of the velocity model provided in the file *vin.bin*, in $z$ direction. Type: real. Default value: 0.02.

5. `dx`: Sampling spacing, in kilometers, of the velocity model provided in the file *vin.bin*, in $x$ direction. Type: real. Default value: 0.02.

6. `dg1`: Sampling spacing, in kilometers, of the B-splines coefficients used for representing the velocity model, in $z$ direction. Type: real. Default value: 0.2.

7. `dg2`:Sampling spacing, in kilometers,  of the B-splines coefficients used for representing the velocity model, in $x$ direction. Type: real. Default value: 0.2.

8. `dt`: Time interval used for ray tracing, in seconds. Type: real Default value: 0.001.

9. `iter_max_loc`: Maximum number of iterations of the l-BFGS-b algorithm, for the *localization* inversion stage. Type: integer. Default value: 150.

10. `iter_max_joint`: Maximum number of iterations of the l-BFGS-b algorithm, for the *joint inversion* stage. Type: integer. Default value: 150.

11. `h`: Integration step used to compute the derivatives of the regularization functions. Type: real. Default value: 0.05.

12. `lambda`: Multiplication term of the regularization functions. Type: real. Default value: 0.05.

13. `sigmaX`: Multiplicative factor applied to the picked positions (`x`), in stereotomography cost function. Used to balance the cost function when the amplitudes of the variables are significantly different [[1](#billette2003practical)]. Type: real. Default value: 1.0.

14. `sigmaZ`: Multiplicative factor applied to the picked positions (`z`), in stereotomography cost function. Used to balance the cost function when the amplitudes of the variables are significantly different [[1](#billette2003practical)]. Type: real. Default value: 1.0.

15. `sigmaPx`: Multiplicative factor applied to the picked slopes (`px`), in stereotomography cost function. Used to balance the cost function when the amplitudes of the variables are significantly different. Type: real. Default value: 1.0.

16. `sigmaPz`: Multiplicative factor applied to the picked slopes (`pz`), in stereotomography cost function. Used to balance the cost function when the amplitudes of the variables are significantly different. Type: real. Default value: 1.0.

17. `sigmaT`: Multiplicative factor applied to the picked traveltimes, in stereotomography cost function. Used to balance the cost function when the amplitudes of the variables are significantly different. Type: real. Default value: 1.0.

18. `factr`: Parameter used to terminate the run of l-BFGS-B when the change in the objective function is sufficiently small [[2](#byrd1995limited)]. Typical values for `factr` in double precision and in a computer with $15$ digits of accuracy are: $\text{factr} = 1 \times 10^{12}$ for low accuracy; $\text{factr} = 1 \times 10^{7}$ for moderate accuracy and $\text{factr} = 1 \times 10^{1}$ for extremely high accuracy. Type: real. Default value: $1.0 \times 10^{7}$.

19. `pgtol`: This is a built-in stopping test of l-BFGS-b based on the projection of the gradient onto the space tangent to the active bounds. The running program terminates when the infinity norm of the gradient becomes sufficiently small. It is advised by the authors to not set `pgtol` values smaller than the square root of the machine precision. Type: real. Default value: $1.0 \times 10^{-5}$.

20. `flag_bounded`: Flag used to select if the L-BFGS-b will run as bounded or unbounded optimization algorithm. ``flag_bounded = 0`` selects unbounded; ``flag_bounded = 1`` selects bounded. Type: integer. Default value: 1.
Note 1: If the algorithm is set to run as bounded, the user must provide the lower and upper bounds for the velocity model by configuring the parameters `v_down` and `v_up`. The bounds for the model ray parameters are as follows: (1) For `x` and `z` coordinates, the program automatic evaluates the bounds from the sampling and number of points in each axis. (2) For time used for tracing source and receiver rays, the bounds must be passed by the user through the configuration parameters `t_down` and `t_up`. (3) For the slopes, the bounds are computed considering the angles passed by the user throgh the input parameters `theta_down` and `theta_up`. 
Note 2: Running the stereotomography in the unbounded mode may lead to unrealistic ray parameters and velocities values. This may cause segmentation fault in the execution. It is strongly recommended to run the stereotomography in the bounded mode.

21. `v_down`: Lower bound for the velocity values if L-BFGS-b is set to be bounded. This input is only used if ``flag_bounded = 1``. Type: real. Default value: 1.4.

22. `v_up`: Upper bound for the velocity values if L-BFGS-b is set to be bounded. This input is only used if ``flag_bounded = 1``. Type: real. Default value: 4.0.

23. `t_down`: Lower bound for the time required for tracing source and receiver rays, in seconds. This input is only used if ``flag_bounded = 1``. Type: real. Default value: 0.0.

24. `t_up`: Upper bound for the time required for tracing source and receiver rays, in seconds. This input is only used if ``flag_bounded = 1``. Type: real. Default value: 4.0.

25. `theta_down`: Lower bound for the angle used to compute the slopes in the ray tracing. This value must be in the range $[0,\, 2]$, internally, the program multiplies this value by $\text{pi}$. This input is only used if ``flag_bounded = 1``. Type: real. Default value: 0.5.

26. `theta_up`: Upper bound for the angle used to compute the slopes in the ray tracing. This value must be in the range $[0,\, 2]$, internally, the program multiplies this value by $\text{pi}$. This input is only used if ``flag_bounded = 1``. Type: real. Default value: 1.5.

27. `flag_reg`: Flag used to select the type of regularization. ``flag_reg = 0`` selects no regularization; ``flag_reg = 1`` selects total variation regularization [[3](#esser2018total)]; and ``flag_reg = 2`` selects Tikhonov regularization [[4](#golub1997tikhonov)]. Type: integer. Default value: 0.

28. `flag_eqmodel`: Flag used to select if the scatterer initial values used to form the initial stereotomography model will be loaded from an external file or evaluated internally, from the picked data provided in a different file. `flag_eqmodel=0` is used for loading the initial scatterer values from the file *modelfile.bin*. `flag_eqmodel=1` is used for computing the initial scatterer values internally, from the picked data provided in the file *picksfile.bin*, using a constant velocity model, with the value obtained from the input parameter `v0`. Type: integer. Default value: 0.

29. `flag_loc`: Flag used to select the execution of the *localization* inversion stage. `flag_loc=1` selects localization, and `flag_loc=0` selects no localization. Type: integer. Default value: 1.

30. `flag_joint`: Flag used to select the execution of the *joint inversion* stage. `flag_joint=1` selects joint inversion, and `flag_joint=0` selects no joint inversion. Type: integer. Default value: 1.

31. `flag_debug_files`: Flag used for selecting if the auxiliary debug files and sub-directories will be created. `flag_debug_file=1` sets the creation of these files and sub-directories. `flag_debug_file=0` only creates necessary files, such as the output velocity model. Note that `flag_debug_file=1` significantly decreases the performance of *hpstomo* due to the creation of several files containing the traced rays paths. Type: integer. Default value: 0.

32. `v0`: Velocity value, in kilometers per second, used to form the constant velocity model employed in the internal evaluation of the initial scatterer values. This parameter is only used when `flag_eqmodel=1`. Type: real. Default value: 1.5.

33. `flag_smooth_grad`: Flag used to select a smooth parametrisation of the B-Splines velocity coefficients in the joint inversion, based on the Bessel smoothing filter [[5](#trinh2017bessel)]. With `flag_smooth_grad=1` the optimised variables are u, the coefficients are `w = w0 + S (u - w0)` (`w0`: initial coefficients, `S`: two passes of the Bessel filter), and the gradient passed to L-BFGS-B is `S dJ/dw`, which is the exact gradient with respect to u. The velocity bounds apply to u. `flag_smooth_grad=0` optimises the coefficients directly. Type: integer. Default value: 0.

34. `L_z`: Length of the Bessel smooth filter in terms of multiples of the B-Splines spacing in the $z$ dimension, *i.e.*, multiples of `dg1`. Only applicable if  `flag_smooth_grad=1`. Type: integer. Default value: 2.

35. `L_x`: Length of the Bessel smooth filter in terms of multiples of the B-Splines spacing in the $x$ dimension, *i.e.*, multiples of `dg2`. Only applicable if  `flag_smooth_grad=1`. Type: integer. Default value: 2

36. `indata_dir`: Path to the directory that contains the input files necessary to run *hpstomo*. Type: character. Default value: *input_data*.

37. `infile`: Name of the file that contains the initial velocity model. Type: character. Default value: *vin.bin*.

38. `picksfile_r`: Name of the file that contains the picked data. Type: character. Default value: *picksfile_r.bin*$.

39. `modelfile_r`: Name of the file that contains the initial scatterer values. Type: character. Default value: *modelfile_r.bin*.

40. `outdata_dir`: Name of the directory created, in the directory where *hpstomo* is executed, to store all the files and sub-directories generated when executing *hpstomo*. Most of these files and sub-directories are only used for debugging (when ``flag_debug_file=1``). The output velocity model is always saved in this directory, in the file *vout.bin*. Type: character. Default value: *output_data*.

The parameters previously listed are employed to customize the operation of *hpstomo*, with their values being defined in the parameters configuration file. Each line in the configuration file should consist of a single parameter name, followed by a space and its corresponding value. The order in which parameter names are written in the file does not matter, as the code automatically identifies each parameter based on its name. An illustrative example of how to correctly create the configuration file is provided as follows. (This configuration file can be used to run the example with the dataset from `section 6`.)

```plaintext
npicks_r 25
nz 41
nx 113
dz 0.1
dx 0.1
dg1 0.5
dg2 0.5
dt 0.002
iter_max_loc 200
iter_max_joint 200
h 0.05
lambda 0.01
sigmaX 1
sigmaZ 1
sigmaPx 1
sigmaPz 1
sigmaT 1
factr 1.0d+1
pgtol 1.0d-6
flag_bounded 1
v_down 1.4
v_up 4.0
t_down 0.0
t_up 4.0
theta_down 0.5
theta_up 1.5
flag_reg 2
flag_eqmodel 0
flag_loc 1
flag_joint 1
flag_debug_files 0
v0 1.5
flag_smooth_grad 0
L_z 2
L_x 2
indata_dir in_data
infile vel_in.bin
picksfile_r picksfile.bin
modelfile_r modelfile.bin
outdata_dir output_data
```
<div id='outputs'/>

## 5. Outputs 

*hpstomo* creates several folders and files in the directory where its binary is run. These files and folders mostly contain information regarding the final results of *hpstomo*, but there are also intermediate files from each iteration of the localization and joint inversion stages that are useful for debugging the tomography process. Depending on the input parameter `flag_debug_files`, the user can configure whether *hpstomo* must save complete information for debugging or only the main results. If `flag_debug_files = 1`, a complete collection of files is saved for debugging. If `flag_debug_files = 0`, only the main results of hpstomo are saved, in a smaller collection of files. It is recommended to always run hpstomo with `flag_debug_files = 0` since the amount of debugging files is considerably high and using these files for debugging is a challenging task.

Regardless of whether `flag_debug_files = 1` or `flag_debug_files = 0`, the following files are always created in the folder specified by the input parameter `outdata_dir`:

- `config.log`: A text file containing the input configuration parameters.

- `fcost_bfgs`: A binary file containing the total misfit values for the iterations of the *joint inversion* stage.

- `fcost_bfgs_loc`: A binary file containing the total misfit values for the iterations of the *localization* stage.

- `fcost_misfit`: A binary file containing only the misfit values between the data vectors for the iterations of the *joint inversion* stage.

- `fcost_reg`: A binary file containing only the misfit values between the regularization terms for the iterations of the *joint inversion* stage.

- `misfit_data`: A binary file containing the independent misfit values of the data parameters for the iterations of the *joint inversion* stage.

- `misfit_data_loc`: A binary file containing the independent misfit values of the data parameters for the iterations of the *localization* stage.

- `model_out`: A binary file containing the final obtained model that forms the scatterer values of the in-depth points.

- `v_out.bin`: A binary file containing the final obtained velocity model.

The following folders are created regardless of whether `flag_debug_files = 1` or `flag_debug_files = 0`, in the folder specified by the input parameter `outdata_dir`. However, the content created on each folder may vary, depending on the value of `flag_debug_files`.

- `output_iterations`: A folder that stores information for each iteration of the optimization algorithm for the *joint inversion* stage. The content in this folder is created only if `flag_debug_files = 1`. 

- `output_localization`: A folder that stores information for each iteration of the optimization algorithm for the *localization* stage. The content in the folder related with the information of each iteration is created only if `flag_debug_files = 1`. Regardless of whether `flag_debug_files = 1` or `flag_debug_files = 0`, two files are always created in this folder: 
    - *coeffs_loc.bin* - A binary file containing the B-Splines coefficients of the velocity model used in the *localization* stage.
    - *velfile_loc.bin* - A binary file containing the velocity model used in the *localization* stage.

- `output_rays`: A folder that stores binary files for all the rays traced during the final iteration of the *joint inversion* stage from the tomographic process. The content in this folder is created only if `flag_debug_files = 1`.

<div id='example'/>

## 6. Example

We provide the data necessary to run an example of stereotomography. These data are available at:
- Barros, Tiago (2026), “Dataset for running hpstomo ”, Mendeley Data, V3, [doi: 10.17632/b36m3sfrzj.3](https://data.mendeley.com/datasets/b36m3sfrzj/3)

The dataset contains both the input and output data needed to run *hpstomo* and validate the results. Additionally, it includes a configuration script to run *hpstomo*, and a `Python` script used to plot the data. More information can be found in the README file included in the dataset.

Version 3 of the dataset was computed with the current version of the code (see [CHANGELOG.md](./CHANGELOG.md)). Results obtained with the earlier versions of the dataset (V1 and V2) correspond to the code before these corrections.

### Synthetic example

`examples/synthetic` contains a small synthetic test (52 events, 3.6 x 1.8 km model with a lateral
gradient and a Gaussian anomaly, 1D initial model), generated with the Python code
[stomo-adjoint](https://github.com/ttlbarros/stomo-adjoint):

```sh
cd examples/synthetic
python make_synthetic.py /path/to/stomo-adjoint     # writes in_data/ and config.par
mpirun -np 2 ../../module input=config.par
python plot_synthetic.py                             # synthetic_result.png
```

With the parameters of `make_synthetic.py`, the RMS velocity error in the illuminated region decreases
from 174 m/s (initial model) to 74 m/s, and the scattering points are recovered within 29 m on average.

### Testing

`make test` (in `src`) compiles and runs `tests/test_gradient.f90`, which compares the adjoint-state
gradient computed by `grad_reflection` with central finite differences of the total misfit, for every
event parameter and every B-spline coefficient (including those at the grid boundary), without
regularisation, with Tikhonov and with total-variation regularisation. The differences decrease as
`dt^2`; with `dt = 1 ms` they are below 1e-3 for the event parameters and below 4e-5 of the largest
coefficient derivative.

It then compiles and runs `tests/test_smoothing.f90`, which checks the smoothing operator used by
`flag_smooth_grad=1` (symmetry, preservation of constants, nonnegative weights, inverse) and the
chain-rule gradient against finite differences.

See [CHANGELOG.md](./CHANGELOG.md) for the list of corrections.

The tests run automatically on every push and pull request (GitHub Actions, see `.github/workflows/ci.yml`). To report a problem or contribute, see [CONTRIBUTING.md](./CONTRIBUTING.md).

<div id='cite'/>

## 7. Citation

If you use *hpstomo*, please cite the archived software:

```bibtex
@software{barros_hpstomo,
  author    = {Barros, Tiago and Freire, Lucas Morais},
  title     = {hpstomo: high-performance stereotomography with MPI and OpenMP},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.24977036},
  url       = {https://doi.org/10.5281/zenodo.24977036}
}
```

This DOI always resolves to the latest version; each release also has its own DOI on Zenodo (v2.0.0: [10.5281/zenodo.24977038](https://doi.org/10.5281/zenodo.24977038)).

<div id='lic'/>

## 8. License

Copyright (c) 2024 Universidade Federal do Rio Grande do Norte (UFRN), Natal.

*hpstomo* software is freely available under the MIT license. See the [LICENSE](./LICENSE) file for more information. For the license acknowledgements of 3rd-party dependencies, refer to the [ACKNOWLEDGEMENTS](./ACKNOWLEDGEMENTS) file.

<div id='refs'/>

## 9. References

<div id='billette2003practical'/> [1] F. Billette, S. L. Begat, P. Podvin, G. Lambaré, Practical aspects and applications of 2D stereotomography, Geophysics 68 (3) (2003) 1008–1021.  

<br />
<div id='byrd1995limited'/> [2] R. Byrd, P. Lu, J. Nocedal, C. Zhu, A limited memory algorithm for bound constrained optimization, SIAM Journal on Scientific Computing 16 (5) (1995) 1190–1208.

<br />
<div id='esser2018total'/> [3] E. Esser, L. Guasch, T. van Leeuwen, A. Y. Aravkin, F. J. Herrmann, Total variation regularization strategies in full-waveform inversion, SIAM Journal on Imaging Sciences 11 (1) (2018) 376–406.

<br />
<div id='golub1997tikhonov'/>[4] G. H. Golub, U. Von Matt, Tikhonov regularization for large scale problems, Citeseer, 1997.

<br />
<div id='trinh2017bessel'/>[5] P.-T. Trinh, R. Brossier, L. Métivier, J. Virieux, P. Wellington, Bessel smoothing filter for spectral-element mesh, Geophysical Journal International 209 (3) (2017) 1489–1512.