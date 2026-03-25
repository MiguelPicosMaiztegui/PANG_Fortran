program test_intersections
  implicit none

  real(8) :: res_edge, res_face

  ! Ejemplo para EdgeIntersect
  res_edge = EdgeIntersect(1.0d0, 2.0d0, 3.0d0, 4.0d0)

  ! Ejemplo para FaceIntersect
  res_face = FaceIntersect(1.0d0, 2.0d0, 3.0d0, &
                           0.0d0, 1.0d0, 2.0d0, &
                           0.0d0, 1.0d0, 4.0d0)

  print *, "Resultado EdgeIntersect = ", res_edge
  print *, "Resultado FaceIntersect = ", res_face

contains

  function EdgeIntersect(i1, k1, i2, k2) result(intersection)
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

  function FaceIntersect(c0,c1,c2,i0,i1,i2,j0,j1,j2) result(intersection)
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

end program test_intersections