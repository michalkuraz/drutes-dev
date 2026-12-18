module global4solver

  use typy

  character(len=64), public :: solver_name
  logical, public :: record_solver_time
  integer, public :: solver_time_file
    
  logical, public :: solver_error

  !> largest accepted true relative residual ||b - Ax||/||b|| of an iterative linear solve
  !! (GMRES, PCGjacobi, PCGilu0, BiCGjacobi, BiCGilu0, GMRESilu0, KRYLOVauto), a solve above it sets
  !! solver_error and femmat rejects the time step; optional line in drutes.conf/solver.conf, default 1e-10
  real(kind=rkind), public :: lin_relres_tol = 1e-10
  
  !> maximal number of iterations of the Krylov solvers (PCGjacobi, PCGilu0, BiCGjacobi, BiCGilu0,
  !! GMRESilu0, KRYLOVauto); optional line in drutes.conf/solver.conf, default 2000;
  !! GMRES keeps its own limit (45 x 10 restarts)
  integer(kind=ikind), public :: lin_maxit = 2000
  

end module global4solver
