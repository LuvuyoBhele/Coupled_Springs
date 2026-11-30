program springs 
    implicit none 
    !n = dimension
    !row = row index
    !col = column index
    !index = for loop index
    integer :: n, row, col, index, mode 
    real :: determinanat, trace, m, k, eigenval !declare determinant, trace, constants and eigenvalue
    !D is factorized matrix
    !TransD is the transpose of D
    !R is the upper tringle in QR factoriztion
    !Q is the matrix being factorized
    !A_original is the original Q before factorization
    !Dv(:)
    !lambda_v(:)
    real, allocatable :: D(:,:), transD(:,:), R(:,:), V(:,:), A_original(:,:), Dv(:), lambda_v(:) !declare adjustable matrices and vectors
    character(len=30) :: filename !declare the name of an output file


    interface !declare the functions and subroutines used in the program
        recursive function det(A) result(retval) !calculate the determinant
            real :: retval 
            real, intent(in) :: A(:,:) !declare the input matrix
        end function det

        function det2(A) result(retval) !calculate the determinant of a 2x2 matrix
            real :: retval 
            real, intent(in) :: A(:,:) !declare the 2x2 matrix
        end function det2

        function det3(A) result(retval) !calculate the determinant of a 3x3 matrix
            real :: retval !declare the determinant
            real, intent(in) :: A(:,:) !declare the 3x3 matrix
        end function det3


        function trans(Q,n) result(retval) !calculate the transpose
            integer, intent(in) :: n !declare the dimension
            real, intent(in) :: Q(n,n) !declare the matrix
            real :: retval(n,n) !declare the transposed matrix
        end function trans

        real function trc(x, n) result(retval) !calculate the trace
            integer, intent(in) :: n !declare the dimension
            real, intent(in) :: x(n, n) !declare the matrix
        end function trc

        subroutine gram_schmidt(Q) !orthogonalise the matrix
            real, intent(inout) :: Q(:,:) !declare the matrix
        end subroutine gram_schmidt

        
        function mtx_multi(mtx1, mtx2, q, n, p) result(retval) !multiply two matrices
            !row_index loop through rows of matrices
            !col_index loop through col of matrices
            !q is the row dimension of mtx1
            !n is the col and row dim of mtx1 and mtx2 respectively
            integer :: row_index, col_index, m, q, p, n 
            real, intent(in) :: mtx1(q,n), mtx2(n,p) !input matrices are adjustable matricies with adjustable dimensions
            real :: mtx3(q,p)  !introduce a matrix with adjustable dimensions
            real :: retval(q,p) !declare the result matrix
        end function mtx_multi

        subroutine Q_i(D,V) !perform one step of the QR iteration
            real, intent(inout) :: D(:,:), V(:,:) !declare the matrices
        end subroutine Q_i

        subroutine eigenvalue_verification(D,V,n) !verify the eigenvalues
            integer, intent(in) :: n !declare the dimension
            real, intent(in) :: D(n,n), V(n,n) !declare the factorized matrix and eigenvectors matrix
        end subroutine eigenvalue_verification

        function sol(A,x) result(retval) !multiply a matrix by a vector
            real, intent(in) :: A(:,:), x(:) !declare the matrix and vector
            real :: retval(size(x)) !declare the result vector
        end function sol

        function eigen_vec(A,x) result(lambda) !calculate an eigenvalue
            real, intent(in) :: A(:,:), x(:) !declare the matrix and eigenvector
            real :: lambda !declare the eigenvalue
        end function eigen_vec

        !subroutine displacement(V,n) !calculate the displacement
        !    integer, intent(in) :: n !declare the dimension
        !    real, intent(in) :: V(n,n) !declare the eigenvector matrix
        !end subroutine displacement

        
        subroutine lowest_eigenvalues(V,n) !find the lowest eigenvalues
            integer, intent(in) :: n !declare the dimension
            real, intent(inout) :: V(n,n) !declare the eigenvector matrix
        end subroutine lowest_eigenvalues

        
        subroutine plot_lowest_modes(D,V,n) !write data for the lowest modes
            integer, intent(in) :: n !declare the dimension
            real, intent(in) :: D(n,n), V(n,n) !declare the matrix and eigenvectors
        end subroutine plot_lowest_modes

        subroutine format_plots(n) !format the xmgrace plots
            integer, intent(in) :: n !declare the dimension
        end subroutine format_plots



    end interface

    m = 2!kg !declare the mass in kilograms
    k = 75! !declare the spring constant

    print*, "Write the dimension number of the matrix" !tell user what input you want from them
    read(*,*) n !ask user to input the desired dimensions of matrix
    allocate(D(n,n)) !Decalare teh type of matrix you're working with
    do row = 1, n !for loop to through each row
        do col = 1, n !for loop to go through each column
            if ( row == col ) then !for the entries on the diagonal
                D(row, col) = 2*(k/m) !declare the valiues in the diagonal
            else if ( row-col == 1 .or. row-col == -1 ) then !if the absolute difference between the column index and row index is 1
                D(row, col) = -1*(k/m)  !those entries must have be defined by -1
            else !all other entries
                D(row,col) = 0 !must be have 0
            end if
        end do
    end do
    print*,'original system' !print the heading for the original matrix
    do row = 1, n !for every row in the matrix D
        
        print*, D(row,:) !print the row out
    end do

    ! Save the original matrix before QR changes D
    allocate(A_original(n,n)) !save space for the original matrix
    A_original = D !copy D before the QR iteration changes it
    open(1,file='original_matrix.dat') !open original_matrix.dat for the iteration matrices
        do row = 1, n !loop through each row
            write(1,*) A_original(row,:) !write each row in original_matrix.dat
        end do
    close(1) !close original_matrix.dat

    !allocate(transD(n,n))
    !!Now we use the trans(Q, n) to check if its a transpose
    !transD = trans(D,size(D,1))
    !if (all(D == transD)) then
!
    !!   print*, "matrix is symmetric"
    !end if

    !Now we compute the trace and determinant
    if (n<12) then 
        determinanat = det(D)
        print*, "The determinant of D: Det(D)=", determinanat
    end if

    !Now we compute the trace
    
    trace = trc(D,size(D,1))
    print*, "The trace of trc(D):", trace

    !call gram_schmidt(transD)
   !
    !allocate(R(n,n))
    !R = mtx_multi(transD,D,n,n,n)
    !!print*, 'The triangle matrix is'
    !do row = 1, n !for every row in the matrix D
    !    print*, R(row,:) !print the row out
    !end do 
    allocate(V(n,n), lambda_v(n)) !declare the eigenvector matrix and eigenvalue vector

    do row = 1, n !loop through every row
        do col = 1, n !loop through every column
            if (col == row) then !check the diagonal entries
                V(row,col) = 1.0 !set diagonal entries to one
            else
                V(row,col) = 0.0 !set all other entries to zero
            end if
        end do
    end do
    
    !QR factorisation
    open(unit=11, file="V_i.dat", status="replace") !open V_i.dat
    close(11) !close V_i.dat
    open(unit=10, file="Q_i.dat", status="replace") !open Q_i.dat
    close(10) !close Q_i.dat
    do index = 1, 100 !perform 50 QR iterations
        call Q_i(D,V) !update D and V
    end do
    

!here we're saving v_i. D*v_i

do mode = 1, n !loop through every mode
    !print*, mode
    write(filename,'("summary_of_mode_",I0,".dat")') mode !create the output filename

    open(12,file=filename, status='replace', action='write') !open this mode's file


    eigenval = eigen_vec(A_original,V(:,mode)) !calculate the eigenvalue
    lambda_v = eigenval * V(:,mode) !calculate lambda*v
    

    !Swrite(12,*) 'mode v', mode
    !do index = 1, n
    !    write(12,*) index, V(index,mode)
    !end do
!
    !write(12,*)
    !!write(12,*) 'Dv'
    Dv = sol(A_original,V(:,mode)) !calculate D*v
    !do index = 1, n
    !    write(12,*) index, Dv(index)
    !end do
!
    !write(12,*)
    !!write(12,*) 'lambda v'
    !eigenval = eigen_vec(A_original,V(:,mode))
    !do index = 1, n
    !    write(12,*) index, V(index,mode)*eigenval
    !end do
    do index = 1, n !loop through every mass
    write(12,*) index, V(index,mode), Dv(index), lambda_v(index) !mass index, V(index,mode), Dv(index), lambda_v(index)
    end do
!
    close(12) !close this mode's file
    
    
end do
!call execute_command_line("xmgrace -nxy col_*.dat")




!    print*,'The trace of the numerical approximation',trace(D)
!    print*,'The determinant of the numerical approximation', det(D)
    !print*, "After Q_i subroutine V is"
    !do row = 1, n !for every row in the matrix D
    !    print*, V(row,:) !print the row out
    !end do



    call eigenvalue_verification(A_original,V,n) !verify all eigenvalues
    !call displacement(V,n)
    print*, "Trace(D)", trc(A_original, n) !print the trace

    if (n<12) then
        print*, "Determinant", det(A_original) !print the determinant
    end if
    
    call lowest_eigenvalues(V,n) !find the lowest eigenvalues and modes
    call plot_lowest_modes(A_original,V,n) !write the lowest mode data
    
    call format_plots(n) !format and plot the graphs
end program springs !finish the program

function trans(Q, n) result(retval) !this function is to calculate the transpose
    integer, intent(in) :: n !n is for the dimension of the matrix
    real, intent(in) :: Q(n,n) !Q is the function being transposed
    real :: retval(n,n) !transposed Q 
    real :: a, b !this will be the index referencing the elements in Q
    integer :: i, j !this is the index to the row and column

    retval = Q !declare retval as Q

    do i = 1, n !looping through row
        do j = i+1, n !looping through col
            a = retval(i,j) !define a as the element in Q(i,j)
            b = retval(j,i) !define b as the element in Q(j,i)
            retval(i,j) = b !redefine element Q(i,j) with var b
            retval(j,i) = a !redefine element Q(j,i) with var a
        end do
    end do

end function trans


recursive real function det(A) result(retval)
    real, intent(in) :: A(:,:)
    integer :: n, i, row, col, sub_row, sub_col
    !n = rank of original matrix
    !i = row index going through original matrix
    !r = for loop row index going through sub matrix 
    !c = for col index going through sub matrix
    !sub_row = element row index for sub matrix
    !sub_col = element col index for sub matrix

    interface !introduce interface so that your function reads
        function det2(A) result(retval)!this function calculates the determinant of a 2x2 matrix
            real :: retval
            real, intent(in) :: A(:,:) !A is the 2x2 matrix 
        end function det2

        function det3(A) result(retval) !this function calculates the determinant of a 3x3 matrix
            real :: retval
            real, intent(in) :: A(:,:) !A is the 3x3 matrix 
        end function det3
    end interface



    real, allocatable :: sub(:,:) !defining submatrix
    real :: C !C that will determine the sign of multiplication

    n = size(A, 1) !defining rank of original matrix

    if (n == 2) then !if rank is two call det2 function
        retval = det2(A) !get this as a result
    else if (n == 3) then !if rank is three call det3 function
        retval = det3(A) !get this as a result
    else
        retval = 0.0 !initialise the determinant
        !now define the submatrix
        do i = 1, n
            allocate(sub(n-1, n-1))!declare exsistence
            !define each element explicitly
            sub_row = 0!intialise the count of the rows
            do row = 2, n !these are all the rows in A we going to go through
                
                sub_row = sub_row + 1 ! start search
                sub_col = 0 !initialise column 
                do col = 1, n !we start by going through every column of A
                    if (col /= i) then !as long as the column we doing lapace expansion in is exluded is exluded from the 
                        sub_col = sub_col + 1 
                        sub(sub_row, sub_col) = A(row, col) !define the element of submatrix
                    end if
                end do
            end do
            

            if ((i / 2) * 2 == i) then !this line checks if j is even or odd
                C = -1.0             ! Even columns get a negative sign in row expansion
            else
                C = 1.0              ! Odd columns get a positive sign
            end if
            ! definition of determinant
            retval = retval + C * A(1, i) * det(sub)
            
            deallocate(sub)

        end do
    end if

end function det




real function det2(A) result(retval)!this function computes matrix of rank2
    real, intent(in) :: A(:,:)
    !explicit formula to calculate the determinant
    retval = A(1,1)*A(2,2) - A(1,2)*A(2,1)
end function det2


real function det3(A) result(retval)!this function computes matrix of rank2
    real, intent(in) :: A(:,:)
    !explicit formula to calculate the determinant
    retval = A(1,1) * (A(2,2)*A(3,3) - A(2,3)*A(3,2)) - A(1,2) * (A(2,1)*A(3,3) - A(2,3)*A(3,1)) + A(1,3) * (A(2,1)*A(3,2) - A(2,2)*A(3,1))
end function det3

real function trc(x, m) result(retval)
    implicit none
    integer, intent(in) :: m
    real, intent(in) :: x(m, m) ! Removed 'allocatable'
    integer :: i                 ! Declared properly; removed duplicate 'n'
    real :: sum_val             ! Avoid using the reserved keyword 'sum'

    sum_val = 0.0
    do i = 1, m
        sum_val = sum_val + x(i, i) ! Changed x(n,n) to x(i,i)
    end do                         ! Fixed missing 'end do'

    retval = sum_val            ! Assigned the result to your return variable
end function trc


function sol(A,x) result(retval)
    real, intent(in) :: A(:,:), x(:) !declaring A as the system we are solving and x is the vector that satisfies the system
    real :: retval(size(x)) ! decarling the constant variable of system
    real :: sum !this will be the sum for each component of the vector constant
    integer :: i, j, n !i = row index; j=column index;n = dimension of vector 
    n = size(A,1) ! dimension of system of matrix
    do i = 1, n ! row index
        sum = 0.0 !the sum of the element in the row
        do j = 1,n !column index
            sum = sum + A(i,j)*x(j) ! Multiply each element in row i of A by the corresponding element in x and add the product to sum
        retval(i)=sum !make sum the resultant value
        end do
    end do
end function sol!

real function dot(p,q) result(retval)
    real, intent(in) :: p(:), q(:) !declare vector p and vector q
    real, allocatable :: prod(:) !declare vector prod
    integer :: index, n !declare index for prod vector, declare n the dimension of vectors
    real :: sum !declare the sum for the summation of of the prod elements

    n = size(p) !the dimensions of the vector
    allocate(prod(n)) !define vector of prod
    sum = 0 !the sum for the final product
    prod = p * q !the mulitiplication of each element to each element to form a vector prod
    do index = 1, n! index of prod vector
        sum = sum + prod(index) !take a en elemnt in prod and and it to sum
    end do
    retval = sum !make sum the out 
end function dot


function eigen_vec(A,x) result(lambda) 

    real, intent(in) :: A(:,:), x(:) !declare system of equations A and constant vector x
    real :: lambda !declare the eigenvalue

    interface !interface to make the introduced functions work
        function sol(A,x) result(retval) !this is the sol function
           real, intent(in) :: A(:,:), x(:)
            real :: retval(size(x))
        end function sol
    end interface

    integer :: n
    real, allocatable :: sol_vec(:)
    
    n = size(A,1) !define the dimension the of A
    allocate(sol_vec(n)) !declare the dimension of sol_vec
    sol_vec = sol(A,x) !define the vector that is created from multiplying A and x
    !print*, "The input vector", x
    !print*, "the solution vector", sol_vec
    !print*, "element we're dividing by", x(1)
    lambda = sol_vec(1)/x(1) !define the eigenvalue as the quotient of the constant vector to solution vector
end function eigen_vec


subroutine gram_schmidt(Q) !create a gram_schmidt subroutine 
    interface
        real function dot(p,q) result(retval)
            real, intent(in) :: p(:), q(:)
        end function
    end interface

    real, intent(inout) :: Q(:,:) !declare the matrix Q which we will make orthogonal
    real :: c, norm !declare c 
    integer n, index1, index2 !declare n to define dimension; index1 as the row index; index1 as the row index

    n = size(Q,1) !define the dimensions by the row of Q

    do index1 = 1, n !for the column index we're orthogonalizing
       ! print*, 'Processing column:', index1
        do index2 = 1, index1-1 !all the vectors we're gonna make orthgonal to
            c = dot(Q(:,index1),Q(:,index2))/dot(Q(:,index2),Q(:,index2)) !this is the normalizing constant for the denominator
        !    print*, 'Projection coefficient:', c
            if (abs(c) > 1.0e-12) then !if condition to make sure normaliziation constant isnt zero
                Q(:,index1) = Q(:,index1) - c*Q(:,index2) !this is how we calculate the next vector
        !        print*, 'Vector after projection:'
        !        print*, Q(:,index1)
            end if

        end do

        norm = sqrt(dot_product(Q(:,index1),Q(:,index1)))!normalise the vector the we diagonalised  

        if (norm > 1.0e-12) then !if the normalisation is greater than zero
            Q(:,index1) = Q(:,index1) / norm !normalise the vector
        !    print*, 'Column after normalisation:', index1
        !    print*, Q(:,index1)
        end if

    end do
    !print*, 'the diagonalized matrix is'
    !do index1 = 1, n
    !    print *, Q(index1,:)
    !end do
!print*,'col 1 and col 2 perp verification:', dot(Q(:,index1),Q(:,index1))

end subroutine gram_schmidt


function mtx_multi(mtx1, mtx2, q, n, p) result(retval)
    integer :: row_index, col_index, m, q, p, n 
    real, intent(in) :: mtx1(q,n), mtx2(n,p) !input matrices are adjustable matricies with adjustable dimensions
    real :: mtx3(q,p)  !introduce a matrix with adjustable dimensions
    real :: retval(q,p) 

    !mtx(matrix,1) this give the number of rows
    !mtx(matrix,2) this give the number of col

    ! Matrix multiplication
    do row_index = 1, q       ! for every row
        do col_index = 1, p    ! for every column
            mtx3(row_index, col_index) = 0.0 !initialise the element
            do m = 1, size(mtx1,1) !this is to multiply and the corresponding row and col from the two matrix
                mtx3(row_index,col_index) = mtx3(row_index,col_index) + mtx1(row_index,m) * mtx2(m,col_index) !here you're multiply the row
            end do
        end do
    end do

    retval = mtx3

    
end function mtx_multi

!function x(omega, time, u, n) result(retval) !i dont think this is relevant
!    !natural freq
!    !time
!    !mode vector
!    real, intent(in) :: omega, time 
!    integer, intent(in) :: n
!    real, intent(in) :: u(n)
!    real :: retval(n)
!    retval = u*cos(omega*time)
!end function x


subroutine Q_i(D,V) !This is to calculate the Q_i
    
    interface !intro interface so the functions can be read 
        subroutine gram_schmidt(D) !this is the function to apply gram-schmidt process on D
            real, intent(inout) :: D(:,:)
        end subroutine gram_schmidt

        function mtx_multi(mtx1, mtx2, q, n, p) result(retval) !This function is introduced for matrix multiplication
            integer :: q, n, p, m 
            !q is the number of rows of matrix1, 
            !n is the number of columns of matrix1 and number of rows of matrix2
            !p is the number of columns for matrix2   
            real, intent(in) :: mtx1(q,n), mtx2(n,p)!mtx1 is matrix1 and mtx2 is matrix2
            real :: retval(q,p)
        end function mtx_multi

        function trans(Q,n) result(retval) !This is the function we're going to transpose
            integer, intent(in) :: n!number of rows and columns of Q
            real, intent(in) :: Q(n,n) !this is the matrix to transpose
            real :: retval(n,n)
        end function trans
    end interface

    real, intent(inout) :: D(:,:), V(:,:)  !D is constant matrix and V is the appoximate of the matrix with eigen modes
    real, allocatable :: Q(:,:), trans_Q(:,:), R(:,:), I(:,:), Q_save(:,:)
    !Q matrix for QR factorization
    !trans_Q is the transpose matrix of Q
    !R is numerical upper right matrix for QR factorization
    !Q_save is the original matrix
    !I is the identity matrix
    integer :: unit, iteration
    integer :: n, row

    n = size(D,1)

    !allocate each matrix as a NxN matrix
    allocate(Q(n,n), trans_Q(n,n), R(n,n), I(n,n), Q_save(n,n))

    Q = D

    call gram_schmidt(Q)

    !print*, "Q after Gram Schmidt"
    !do row = 1, n
    !    print*, Q(row,:)
    !end do

    Q_save = Q !save origanal Q

    trans_Q = trans(Q,n) !define transpose Q

    !I = mtx_multi(trans_Q,Q,n,n,n)

    !print*, "The verification of orthogonality"
    !do row = 1, n
    !    print*, I(row,:)
    !end do

    R = mtx_multi(trans_Q,D,n,n,n) !calculate R

    !print*, "R becomes"
    !do row = 1, n
    !    print*, R(row,:)
    !end do

    ! Check V before multiplication
    !print*, "V before multiplication"
    !do row = 1, n
    !    print*, V(row,:)
    !end do

    Q = mtx_multi(R,Q,n,n,n)!calculate the factorized Q_i

        


    !save Q_r in a .dat file
    open(10, file="D_r+1.dat", status="unknown", position="append")!open Q_i.dat

    write(10,*) "D_{i+1}" !write "Q_{i+1}"
    do row = 1, n !loop through the row
        write(10,*) Q(row,:) !write the row of matrix Q_i line by line in Q_i.dat
    end do
    write(10,*) !write a space in Q_i.dat

    close(10) !close the file

    !print*, "Q_{i+1} becomes"
    !do row = 1, n
    !    print*, Q(row,:)
    !end do

    D = Q !redfine D couse we want to reuse it to caluculate the next Q_i

    ! Check the saved orthogonal matrix
    !print*, "Q_save used for eigenvectors"
    !do row = 1, n
    !    print*, Q_save(row,:)
    !end do

    V = mtx_multi(V,Q_save,n,n,n)!calculate V_i
    !save V_r in a .dat file
    open(unit=11, file="V_i.dat", status="unknown", position="append")!open V_i.dat

    write(11,*) "V_{i+1}" !in V_i.dat write V_{i+1}
    do row = 1, n !loop the every row
        write(11,*) V(row,:) !in V_i.dat write the row V_{i+1}
    end do
    write(11,*) !in V_i.dat write a open line
    
    close(11) !close the the file

    !print*, "V_{i+1} becomes"
    !do row = 1, n
    !    print*, V(row,:)
    !end do



end subroutine Q_i


!finish this subroutine
subroutine eigenvalue_verification(D,V,n) 
    !V is the matrix that contains modes
    !D is the original matrix
    !Q is the matrix with the eigenvalue
    !n is the dimension
    !d_eigen_val 
    !pi_lambda
    !sigma_lambda
    !angular_freq
    !freq
    real, intent(in) :: D(n,n), V(n,n)
    integer, intent(in) :: n
    real :: d_eigen_val, pi_lambda, sigma_lambda, pi, angular_freq, freq
    real :: v_i(n)
    integer :: unit
 
    interface
        function eigen_vec(A,x) result(lambda) 
            real, intent(in) :: A(:,:), x(:) !declare system of equations A and constant vector x
            real :: lambda !declare the eigenvalue
        end function eigen_vec

        function sol(A,x) result(retval)
            real, intent(in) :: A(:,:), x(:) !declaring A as the system we are solving and x is the vector that satisfies the system
            real :: retval(size(x)) ! decarling the constant variable of system
            real :: sum !this will be the sum for each component of the vector constant
            integer :: i, j, n !i = row index; j=column index;n = dimension of vector 
        end function sol
    end interface

    integer :: row, col
    print*, 'start verification'

    pi = acos(-1.0)
    pi_lambda = 1 !this is to calculate the product of the eigenvalues
    sigma_lambda = 0 !this is to calculate the sum of the eigenvalues
    open(13, file='eigenvalues.txt', status='replace', action='write') !open eigenvalues.dat
    !open(14, file='eigenvalues_only.dat', status='replace', action='write')
    write(13,'(A20,A20,A20)') 'Eigenvalue', 'Angular_frequency', 'Frequency' !write the headers the headers of the file

    do col = 1, n !col index
        v_i = V(:,col) !get the eigenvector for this column
        d_eigen_val = eigen_vec(D,v_i) !calculate the eigenvalue for v_i

        angular_freq = sqrt(d_eigen_val) !calculate the angular frequency
        freq = angular_freq/(2*pi) !calculate the normal frequency

        write(13,'(F20.6,F20.6,F20.6)') d_eigen_val, angular_freq, freq !write the eigenvalue and frequencies to the file
        !write(14,*) d_eigen_val, angular_freq, freq
        sigma_lambda = sigma_lambda + d_eigen_val !add D eigenvalue to the sum of eigenvalues
        pi_lambda = pi_lambda*d_eigen_val !multiply D eigenvalue by the product of eigenvalues
    end do

    close(13) !close eigenvalues.dat
    !close(14)



    print*, "sigma_lambda =", sigma_lambda !print the sum of the eigenvalues
    print*, "pi_lambda =", pi_lambda !print the product of the eigenvalues
end subroutine eigenvalue_verification

!subroutine displacement(V,n) !calculate the displacement of each mass
!
!    integer, intent(in) :: n !declare the number of masses
!    real, intent(in) :: V(n,n) !declare the matrix of eigenvectors
!    real :: eigenvalue, ang_freq, frq !declare the eigenvalue, angular frequency and frequency
!    real :: x_mode(n) !declare the displacement vector for one mode
!    integer :: i, mass_index !declare the mode and mass indices
!
!    interface
!        function x(omega, time, u, n) result(retval) !declare the displacement function
!            real, intent(in) :: omega, time !declare the angular frequency and time
!            integer, intent(in)  :: n !declare the dimension
!            real, intent(in) :: u(n) !declare the eigenvector
!            real :: retval(size(u)) !declare the displacement vector
!        end function x
!    end interface
!
!    open(13, file='eigenvalues.dat', status='old', action='read') !open eigenvalues.dat for reading
!    open(14, file='plot.dat', status='replace', action='write') !open plot.dat for writing
!    read(13,*) !skip the header line
!
!    
!    do i = 1, n !loop through every eigenmode
!        read(13,*) eigenvalue, ang_freq, frq !read the values for this mode
!
!        x_mode = x(ang_freq, 0.0, V(:,i), n) !calculate the displacement at time zero
!
!        do mass_index = 1, n !loop through every mass
!            write(14,*) mass_index, x_mode(mass_index) !write the mass index and displacement
!        end do
!
!        write(14,*) !write a blank line between modes
!    end do
!
!    close(13) !close eigenvalues.dat
!    close(14) !close plot.dat
!
!    !call execute_command_line("xmgrace plot.dat") 
!
!end subroutine displacement 




subroutine lowest_eigenvalues(V,n) !find the five lowest eigenvalues and modes

    integer, intent(in) :: n !declare the dimension
    real, intent(inout) :: V(n,n) !declare the eigenvector matrix

    real :: eigenvalues(n), k !declare eigenvalues(n) = eigenvalues vector and k = temporary value
    real :: k_mode(n) !declare a temporary eigenvector

    integer :: i, j, min_index, index !declare sorting indices
    integer :: mode_indices(n) !store the original mode numbers

    ! Read eigenvalues from file

    open(13, file='eigenvalues.txt', status='old', action='read') !open eigenvalues.dat

    read(13,*) !skip the header line

    do i = 1, n !loop through every eigenvalue
        read(13,*) eigenvalues(i) !read each eigenvalue
    end do

    close(13) !close eigenvalues.dat


    do i = 1, n !loop through every mode
        mode_indices(i) = i !store the original mode number
    end do

    ! Sort eigenvalues and corresponding modes from smallest eigenvalue to largest eigenvalue
    do i = 1, n-1 !loop through the eigenvalues
        min_index = i !assume this position contains the lowest value
        do j = i+1, n !compare the rest of the eigenvalues
            if (eigenvalues(j) < eigenvalues(min_index)) then !check for a lower eigenvalue
                min_index = j !save the position of the lower eigenvalue
            end if
        end do
        ! Swap eigenvalues
        k = eigenvalues(i) !save the current eigenvalue
        eigenvalues(i) = eigenvalues(min_index) !move the lowest eigenvalue to the current position
        eigenvalues(min_index) = temp !move the old value to the lowest position

        ! Swap corresponding mode columns
        k_mode = V(:,i) !save the current eigenvector
        V(:,i) = V(:,min_index) !move the corresponding eigenvector
        V(:,min_index) = k_mode !put the old eigenvector in the other position

        ! Swap original mode indices
        index = mode_indices(i) !save the current mode number
        mode_indices(i) = mode_indices(min_index) !move the matching mode number
        mode_indices(min_index) = index !put the old mode number in the other position

    end do

    ! Write lowest five eigenvalues and modes

    open(14, file='lowest_5_eigenvalues.dat', & !open the eigenvalue output file
         status='replace', action='write')

    open(15, file='lowest_5_modes.dat', & !open the eigenmode output file
         status='replace', action='write')

    do i = 1, 5 !loop through the five lowest modes

        write(14,*) eigenvalues(i) !in lowest_5_modes.dat write eigenvalue

        write(15,*) 'Mode', mode_indices(i) !write the mode number

        do j = 1, n !loop through the eigenvector components
            write(15,*) j, V(j,i) !write the mass index and eigenvector value
        end do

        write(15,*) !write a blank line

    end do

    close(14) !close the eigenvalue output file
    close(15) !close the eigenmode output file

end subroutine lowest_eigenvalues


subroutine plot_lowest_modes(D,V,n) !write data for the lowest modes

    integer, intent(in) :: n !declare the dimension
    real, intent(in) :: D(n,n), V(n,n) !declare the system matrix and eigenvector matrix

    real :: Dv(n), lambda_v(n), eigenval !declare vectors obtained from multiplying with original matrix eignvalue and eigenvalue
    integer :: mode, index !declare the mode and mass indices
    character(len=30) :: filename !declare the output filename
    character(len=300) :: command !declare the plotting command
    character(len=10) :: mode_text !declare text for the mode number

    interface
        function eigen_vec(A,x) result(lambda) !declare the eigenvector function
            real, intent(in) :: A(:,:), x(:) !declare the matrix and vector
            real :: lambda !declare the eigenvalue
        end function eigen_vec

        function sol(A,x) result(retval) !declare the matrix multiplication function
            real, intent(in) :: A(:,:), x(:) !declare the matrix and vector
            real :: retval(size(x)) !declare the result vector
        end function sol
    end interface

    ! Verify each of the five lowest eigenmodes
    do mode = 1, 5 !loop through the five lowest modes

        write(filename,'("mode_",I0,".dat")') mode !create the filename for this mode

        open(12,file=filename,status='replace',action='write') !open this mode's data file

        eigenval = eigen_vec(D,V(:,mode)) !calculate the eigenvalue
        Dv = sol(D,V(:,mode)) !calculate the vector from multiplying D and v
        lambda_v = eigenval*V(:,mode) !mutiply lambda an v

        do index = 1,n !loop through every mass
            write(12,*) index, V(index,mode), Dv(index), lambda_v(index) !write the mass index, eigenvector, Dv, and lambda_v values to the file
        end do

        close(12) !close this mode's data file

    end do

    


    !Plot all five eigenmodes on one graph
    open(12, file='eigenmodes.dat', status='replace', action='write') !open the combined eigenmode file

    do index = 1,n !loop through every mass
        write(12,*) index, (V(index,mode), mode=1,5) !write the value for each lowest mode
    end do

    close(12) !close the combined eigenmode file

    ! Write all five lambda*v_i vectors to one file
    open(12, file='lambda_modes.dat', status='replace', action='write') !open the lambda_v file

    do index = 1,n !loop through every mass
        write(12,*) index, (eigen_vec(D,V(:,mode))*V(index,mode), mode=1,5,n) !write lambda times v for every mode
    end do

    close(12) !close the lambda_v file

    !call execute_command_line('xmgrace -nxy eigenmodes.dat &')

end subroutine plot_lowest_modes

!AI was used to help me format the graphs in xmgrace batch files through code
subroutine format_plots(n) !create xmgrace batch files

    integer, intent(in) :: n !declare the dimension
    integer :: mode !declare the mode number
    character(len=30) :: filename, batchfile, mode_text !declare file and mode names
    character(len=300) :: command !declare the xmgrace command

    ! GOAL 1: Five separate eigenvector verification graphs

    do mode = 1, min(5,n) !loop through the five lowest modes

        write(mode_text,'(I0)') mode !convert the mode number to text
        write(filename,'("mode_",I0,".dat")') mode !create the data filename
        write(batchfile,'("mode_",I0,".bat")') mode !create the batch filename

        open(20,file=trim(batchfile),status='replace') !open this mode's batch file

        write(20,'(A)') 'title "Mode '//trim(mode_text)//' Verification"' !set the graph title
        write(20,'(A)') 'xaxis label "Mass Index"' !label the x-axis
        write(20,'(A)') 'yaxis label "Value"' !label the y-axis
        write(20,'(A)') 'legend on' !turn the legend on
        write(20,'(A)') 's0 legend "vi"' !name the eigenvector curve
        write(20,'(A)') 's1 legend "Dvi"' !name the D times v curve
        write(20,'(A)') 's2 legend "lambda_vi"' !name the lambda times v curve

        close(20) !close this mode's batch file

        command = 'xmgrace -nxy '//trim(filename)// & !build the xmgrace command
                  ' -batch '//trim(batchfile)//' &' !add the batch file and run in background

        call execute_command_line(trim(command)) !run xmgrace for this mode

    end do


    !All five eigenmodes on one graph
    open(20,file='eigenmodes.bat',status='replace') !open the eigenmode batch file

    write(20,'(A)') 'title "Five Lowest Eigenmodes"' !set the graph title
    write(20,'(A)') 'xaxis label "Mass Index"' !label the x-axis
    write(20,'(A)') 'yaxis label "Displacement"' !label the y-axis
    write(20,'(A)') 'legend on' !turn the legend on
    write(20,'(A)') 's0 legend "Mode 1"' !name mode one
    write(20,'(A)') 's1 legend "Mode 2"' !name mode two
    write(20,'(A)') 's2 legend "Mode 3"' !name mode three
    write(20,'(A)') 's3 legend "Mode 4"' !name mode four
    write(20,'(A)') 's4 legend "Mode 5"' !name mode five

    close(20) !close the eigenmode batch file

    command = 'xmgrace -nxy eigenmodes.dat -batch eigenmodes.bat &' !build the combined eigenmode command
    call execute_command_line(trim(command)) !plot all five eigenmodes


    ! GOAL 3: All five lambda*v_i curves on one graph

    open(20,file='lambda_modes.bat',status='replace') !open the lambda-v batch file

    write(20,'(A)') 'title "Lambda Times Eigenvectors"' !set the graph title
    write(20,'(A)') 'xaxis label "Mass Index"' !label the x-axis
    write(20,'(A)') 'yaxis label "Lambda vi"' !label the y-axis
    write(20,'(A)') 'legend on' !turn the legend on
    write(20,'(A)') 's0 legend "Lambda v1"' !name lambda times v1
    write(20,'(A)') 's1 legend "Lambda v2"' !name lambda times v2
    write(20,'(A)') 's2 legend "Lambda v3"' !name lambda times v3
    write(20,'(A)') 's3 legend "Lambda v4"' !name lambda times v4
    write(20,'(A)') 's4 legend "Lambda v5"' !name lambda times v5

    close(20) !close the lambda-v batch file

    command = 'xmgrace -nxy lambda_modes.dat -batch lambda_modes.bat &' !build the lambda-v command
    call execute_command_line(trim(command)) !plot all lambda times eigenvector curves

end subroutine format_plots !finish formatting the plots
