!********************************
! ATOMIC DISPLACEMENT GENERATOR
!********************************
! This program changes the atomic 
! postions by value of d=0.01A
!********************************
!       BRUTE FORCE METHOD
!********************************
! Last Modified: April 26, 2025.
!********************************

PROGRAM displace
        IMPLICIT NONE

        INTEGER :: i, j, ii, counter, count
        INTEGER :: nat            ! Total atoms
        INTEGER :: status         ! File I/O status
        CHARACTER(len=80) :: msg  ! Error message
        CHARACTER(len=10) :: name ! Displacement File name
        REAL :: val1, val2, val3  ! Read values in the file
        REAL :: delta             ! Displacement value (angstrom)
        REAL, DIMENSION(:,:), ALLOCATABLE :: r1, r2 
        ! r1 stores original supercell coordinates
        ! r2 stores displaced supercell coordinates
        
        PRINT *, "Total number of atoms in supercell: "
        READ (*,*) nat

        ALLOCATE (r1(nat,3), r2(nat,3)) ! Designate the array size

        ! Read supercell coordinates from supercell.in file
        OPEN(UNIT=12, FILE="supercell.in", STATUS="OLD", ACTION="READ", &
                IOSTAT=status, IOMSG=msg)

        ! Check if file exists
openif: IF (status==0) THEN
                ! File found. Now Read data

                counter = 0

       readrow: DO i = 1, nat ! Read columnwise
                                READ (12,*,IOSTAT=status) val1, &
                                        val2, val3
                                ! val1 reads x coordinate
                                ! val2 reads y coordinate
                                ! val3 reads z coordinate
                                PRINT *, val1, val2, val3
                                IF (status/=0) EXIT
                                r1(i,1) = val1 ! Store x coordinate
                                r1(i,2) = val2 ! Store y coordinate
                                r1(i,3) = val3 ! Store z coordinate
                                counter = counter + 1
                END DO readrow

        ELSE ! A READ error occured
                WRITE (*,1010) status
                1010 FORMAT ("Error opening file: IOSTAT = ", I6)          
                WRITE (*,1020) TRIM(msg)
                1020 FORMAT (A)
        END IF openif
        
                !**************************************************
                !            END OF FILE READING PROCESS
                !**************************************************   

                !**************************************************
                !            BRUTE FORCE ALGORITHM STARTS
                !**************************************************   
        
        delta = 0.01d0
        count = 0
        DO i = 1, nat ! Loop over each atom
                DO j = 1, 3 ! Loop over x y z

                        !Reset equilibrium coordinates
                        DO ii = 1, nat
                                r2(ii,1) = r1(ii,1)
                                r2(ii,2) = r1(ii,2)
                                r2(ii,3) = r1(ii,3)
                        END DO

                        DO ii = 1, nat
                                PRINT *, r1(ii,1) 
                                PRINT *, r1(ii,2) 
                                PRINT *, r1(ii,3) 
                        END DO
                        

                        ! +delta displacement
                        r2(i,j) = MODULO(r2(i,j) + delta, 1.0d0)
                        PRINT *, r2(i,j)
                        count = count + 1
                        WRITE (name, '(I3.3)') count ! INT to CHAR
                        OPEN (UNIT=13, FILE=trim(name)//'.in', & 
                                ACTION='WRITE')
                write1: DO ii = 1, nat
                                WRITE (13,"(3F15.10)") r2(ii,1), &
                                        r2(ii,2), r2(ii,3)
                        END DO write1
                        CLOSE (13)

                !**************************************************
                !            END OF +DELTA DISPLACEMENT
                !**************************************************   

                        !Reset equilibrium coordinates
                        DO ii = 1, nat
                                r2(ii,1) = r1(ii,1)
                                r2(ii,2) = r1(ii,2)
                                r2(ii,3) = r1(ii,3)
                        END DO

                        ! -delta displacement
                        r2(i,j) = MODULO(r2(i,j) - delta, 1.0d0)
                        PRINT *, r2(i,j)
                        count = count + 1
                        WRITE (name, '(I3.3)') count ! INT to CHAR
                        OPEN (UNIT=14, FILE=trim(name)//'.in', &
                                ACTION='WRITE')
                write2: DO ii = 1, nat
                                WRITE (14,"(3F15.10)") r2(ii,1), &
                                       r2(ii,2), r2(ii,3)
                        END DO write2 
                        CLOSE (14)

                !**************************************************
                !            END OF -DELTA DISPLACEMENT
                !**************************************************   

                END DO
        END DO


        END PROGRAM displace
