      program NEKTON

      include 'mpif.h'
      integer comm
      comm = MPI_COMM_WORLD

      call nek_init(comm)
      call u2_native_advance
      call nek_end()

      end
