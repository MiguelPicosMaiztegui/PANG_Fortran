program test_module
    use intersections_module
    use matrixsolver_module
    implicit none
    integer :: face, plane, parent1, parent2
    integer :: S1(4,6)
    real(8) :: res_edge, res_face
    real(8) :: tol
    real(8) :: Points(3,4)
    logical :: PFaces(8,4)
    integer :: i,n,n_new
    real(8) :: Matrix(4,4), MatrixInv(4,4), resultado(4,4)

    res_edge = EdgeIntersect(1.0d0, 2.0d0, 3.0d0, 4.0d0)
    res_face = FaceIntersect(1.0d0, 2.0d0, 3.0d0, &
                             0.0d0, 1.0d0, 2.0d0, &
                             0.0d0, 1.0d0, 4.0d0)

    print *, "Resultado EdgeIntersect = ", res_edge
    print *, "Resultado FaceIntersect = ", res_face

    face = 1
    plane = 1
    S1 = reshape([1,1,1,1, 1,1,1,1, 1,1,1,1, 1,1,1,1, 1,1,1,1, 1,1,1,1],[4,6],order=[2,1])
    call Parents(face, plane, S1, parent1, parent2)
    print *, "Resultado Parents = ", parent1, parent2

    n = 4
    Points = reshape([1.0,1.0,1.0, 1.0,1.0,1.0, 2.3,1.0,2.0, 2.3,1.0,2.0],[3,4])
    PFaces = reshape([.true.,.true.,.false.,.true.,.false.,.true.,.false.,.true.,.false.,&
                      .true.,.true.,.false.,.true.,.false.,.true.,.false.,.true.,.false.,&
                      .true.,.true.,.false.,.true.,.false.,.true.,.false.,.true.,.false.,&
                      .true.,.true.,.false.,.true.,.false.,.true.,.false.,.true.,.false.],[8,4])
    call RemoveDoubles3D(Points, PFaces, n, n_new, tol)
    print *, "Resultado Remove doubles = ", n_new, Points

    Points = reshape([0.,0.,1.0, -1.0,2.0,1.0, -1.,-3.,1., -1.,1.,1.],[3,4])
    call SortPoints(Points, n)
    print *, "Resultado Sort = "
    do i = 1, 3
        print *, Points(i,:)
    end do

    !Matrix = reshape([1.,2.,3.,4.,1.,4.,9.,16.,1.,8.,27.,64.,1.,16.,81.,256.],[4,4],order=[2,1])
    !MatrixInv = Inverse4x4(Matrix,4)
    !print *, "Resultado Matrix = "
    !do i = 1, 4
    !    print *, Matrix(i,:)
    !end do
    !print *, "Resultado Inverse4x4 = "
    !do i = 1, 4
    !    print *, MatrixInv(i,:)
    !end do
    !resultado = matmul(Matrix,MatrixInv)
    !do i = 1, 4
    !    print *, resultado(i,:)
    !end do
end program test_module