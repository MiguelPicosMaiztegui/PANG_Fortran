module intersections_module
    use matrixsolver_module
    implicit none
    private
    public :: EdgeIntersect, FaceIntersect, Parents, RemoveDoubles3D, SortPoints

    integer, parameter :: jmap(2,6) = reshape([3,2,2,1,1,1, 4,4,3,4,3,2],[2,6], order=[2,1])
    integer, parameter :: cmap(2,6) = reshape([1,1,1,2,2,3, 2,3,4,3,4,4],[2,6], order=[2,1])
    integer, parameter :: Imap(4,4) = reshape([0,1,2,3, 1,0,4,5, 2,4,0,6, 3,5,6,0],[4,4], order=[2,1])
    integer, parameter :: JJmap(6,6) = reshape([0,1,1,2,2,0, 0,0,1,3,0,3, 0,0,0,0,4,4,&
                                                0,0,0,0,2,3, 0,0,0,0,0,4, 0,0,0,0,0,0],[6,6], order=[2,1])
    integer, parameter :: Adj(6,6)  =  reshape([0,1,1,1,1,0, 0,0,1,1,0,1, 0,0,0,0,1,1,&
                                                0,0,0,0,1,1, 0,0,0,0,0,1, 0,0,0,0,0,0],[6,6], order=[2,1])
    integer, parameter :: Kmap(3,4) = reshape([2,1,1,1, 3,3,2,2, 4,4,4,3],[3,4], order=[2,1])


contains

    pure function EdgeIntersect(i1, k1, i2, k2) result(intersection)
        implicit none
        real(8), intent(in) :: i1, k1, i2, k2
        real(8) :: intersection
        real(8) :: factor

        if (abs(i1 - i2) < 1.0d-15) then
            factor = i1 / (i1 - i2)
            intersection = k1 + factor * (k2 - k1)
        else
            intersection = (i1*k2 - k1*i2) / (i1 - i2)
        end if
    end function EdgeIntersect


    pure function FaceIntersect(c0,c1,c2,i0,i1,i2,j0,j1,j2) result(intersection)
        implicit none
        real(8), intent(in) :: c0,c1,c2
        real(8), intent(in) :: i0,i1,i2
        real(8), intent(in) :: j0,j1,j2
        real(8) :: intersection
        real(8) :: divisor, num1, num2
        real(8) :: Adj0, Adj1, Adj2

        divisor = (i1-i0)*(j2-j0) - (i2-i0)*(j1-j0)

        if (abs(divisor) < 1.0d-15) then
            Adj0 = i1*j2 - i2*j1
            Adj1 = i2*j0 - i0*j2
            Adj2 = i0*j1 - i1*j0

            intersection = (c0*Adj0 + c1*Adj1 + c2*Adj2) / (Adj0 + Adj1 + Adj2)
        else
            num1 = j0 * (i2-i0) - i0 * (j2-j0)
            num2 = i0 * (j1-j0) - j0 * (i1-i0)

            intersection = c0 + (c1-c0)*num1/divisor + (c2-c0)*num2/divisor
        end if
    end function FaceIntersect

    subroutine Parents(face, plane, S1, parent1, parent2)
        implicit none

        integer, intent(in) :: face, plane
        integer, intent(in) :: S1(4,6)
        integer, intent(out) :: parent1,parent2

        integer :: numlist, i
        integer :: p1, p2
        integer :: listings(6)

        numlist = 0
        do i = 1,6
            if(S1(plane,i) /= 0) then
                numlist = numlist + 1
                listings(numlist) = i
            end if
        end do

        parent1 = -1
        parent2 = -1
        do p1 = 1, numlist-1
            do p2 = p1+1, numlist
                if(JJmap(listings(p1), listings(p2)) == face) then
                    parent1 = listings(p1)
                    parent2 = listings(p2)
                    return
                end if
            end do
        end do
    end subroutine Parents
    
    subroutine RemoveDoubles3D(Points, PFaces, n, n_new, tol)
        integer, intent(in) :: n
        real(8), intent(in) :: tol
        integer, intent(out) :: n_new
        real(8), intent(inout) :: Points(3,n)
        logical, intent(inout) :: PFaces(8,n)
        
        real(8) :: eps
        integer :: i,j
        logical :: keep

        if (tol<1.0d-15) then
            eps = 1.0d-15
        else
            eps = tol
        end if
        
        n_new = 0
        do i = 1, n
            keep = .true.
            do j = 1, n_new
                if(all(abs(Points(:,i) - Points(:,j)) <tol)) then
                    keep = .false.
                    exit
                end if
            end do
            if (keep) then
                n_new = n_new + 1
                if (n_new /= i) then
                    Points(:,n_new) = Points(:,i)
                    PFaces(:,n_new) = PFaces(:,i)
                end if
            end if
        end do
    end subroutine RemoveDoubles3D

    subroutine SortPoints(Points, nPoints)
        implicit none
        integer, intent(in) :: nPoints
        real(8), intent(inout) :: Points(3,nPoints)

        real(8) :: Center(3)
        real(8) :: e1(3), e2(3)
        real(8) :: argument(nPoints)
        integer :: i, j, k, index
        real(8) :: X, Y, d, minval
        real(8) :: tmp(3)
        logical :: used(nPoints)

        Center = 0.0d0
        do i = 1, nPoints
            Center = Center + Points(:,i)
        end do
        Center = Center / dble(nPoints)

        do i = 1, 3
            e1(i) = Points(i,1) - Center(i)
            e2(i) = Points(i,2) - Center(i)
        end do

        do i = 1, nPoints
            X = 0.0d0
            Y = 0.0d0
            do k = 1, 3
                d = Points(k,i) - Center(k)
                X = X + d*e1(k)
                Y = Y + d*e2(k)
            end do
            argument(i) = atan2(Y,X)
        end do

        used = .false.
        do i = 1, nPoints
            minval = 1.0d100
            index = 0
            do j = 1, nPoints
                if (.not. used(j) .and. argument(j) < minval) then
                    minval = argument(j)
                    index = j
                end if
            end do
            if (i /= index) then
                tmp = Points(:,i)
                Points(:,i) = Points(:,index)
                Points(:,index) = tmp
            end if
            used(index) = .true.
        end do
    end subroutine SortPoints

    subroutine MortarIntPoly(Points, PFaces, M, X, Y, type)
        real(8), intent(in) :: Points(:,:)
        integer, intent(in) :: PFaces(:,:)
        real(8), intent(inout) :: M(4,4)
        real(8), intent(inout) :: X(4,4),Y(4,4)
        character, intent(in) :: type

        real(8) :: XInt(4,4),YInt(4,4)
        real(8) :: Centre(3)
        integer :: numPoints
        integer :: i

        numPoints = SIZE(Points,2)
        XInt = Inverse4x4(XInt,4)
        YInt = Inverse4x4(YInt,4)
        Centre = 0.0d0
        do i = 1, numPoints
            Centre = Centre + Points(:,i)
        end do
        Centre = Centre / dble(numPoints)
    end subroutine MortarIntPoly
end module intersections_module