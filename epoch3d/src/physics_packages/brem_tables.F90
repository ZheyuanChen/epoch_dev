! Copyright (C) 2009-2019 University of Warwick
!
! This program is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.

MODULE brem_tables

  USE constants, ONLY: num
  USE shared_data, ONLY: interpolation_state
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: brem_linear, brem_inverse_cdf

CONTAINS


  SUBROUTINE bracket(grid, n, x, hint1, hint2, lo, hi, fraction, edge)

    REAL(num), INTENT(IN) :: grid(:), x
    INTEGER, INTENT(IN) :: n
    INTEGER, INTENT(INOUT) :: hint1, hint2
    INTEGER, INTENT(OUT) :: lo, hi
    REAL(num), INTENT(OUT) :: fraction
    LOGICAL, INTENT(OUT) :: edge
    INTEGER :: mid

    ! Reuse indices only. Consecutive calls can use different tables.
    lo = hint1
    hi = hint2
    edge = .FALSE.
    IF (lo >= 1 .AND. hi <= n .AND. hi == lo + 1) THEN
      IF (x >= grid(hi) .AND. hi < n) THEN
        lo = hi
        hi = hi + 1
      ELSE IF (x <= grid(lo) .AND. lo > 1) THEN
        hi = lo
        lo = lo - 1
      END IF
      IF (grid(lo) < x .AND. x < grid(hi)) THEN
        fraction = (x - grid(lo)) / (grid(hi) - grid(lo))
        hint1 = lo
        hint2 = hi
        RETURN
      END IF
    END IF

    lo = 1
    hi = n
    IF (x <= grid(lo) .OR. x >= grid(hi)) THEN
      edge = .TRUE.
      fraction = MERGE(0.0_num, 1.0_num, x <= grid(lo))
      hint1 = 1
      hint2 = 1
      RETURN
    END IF

    ! For an exact match, use the first point of a CDF plateau.
    DO WHILE (hi - lo > 1)
      mid = (lo + hi) / 2
      IF (grid(mid) >= x) THEN
        hi = mid
      ELSE
        lo = mid
      END IF
    END DO
    fraction = (x - grid(lo)) / (grid(hi) - grid(lo))
    hint1 = lo
    hint2 = hi

  END SUBROUTINE bracket



  FUNCTION brem_linear(x_in, nx, x, values, state, edge) RESULT(value)

    REAL(num), INTENT(IN) :: x_in, x(:), values(:)
    INTEGER, INTENT(IN) :: nx
    TYPE(interpolation_state), INTENT(INOUT) :: state
    LOGICAL, INTENT(OUT) :: edge
    REAL(num) :: value, fx
    INTEGER :: lo, hi

    CALL bracket(x, nx, x_in, state%ix1, state%ix2, lo, hi, fx, edge)
    value = (1.0_num - fx) * values(lo) + fx * values(hi)
    state%x = x_in
    state%val1d = value

  END FUNCTION brem_linear



  FUNCTION brem_inverse_cdf(x_in, p_value, nx, ny, x, y, p_table, state, &
      x_edge, p_edge) RESULT(value)

    REAL(num), INTENT(IN) :: x_in, p_value, x(:), y(:,:), p_table(:,:)
    INTEGER, INTENT(IN) :: nx, ny
    TYPE(interpolation_state), INTENT(INOUT) :: state
    LOGICAL, INTENT(OUT) :: x_edge, p_edge
    INTEGER :: i, rows(2), lo, hi, ix
    REAL(num) :: value, fx, fp, sample(2)
    LOGICAL :: edge

    ! Invert each neighbouring CDF before interpolating in energy.
    CALL bracket(x, nx, x_in, state%ix1, state%ix2, rows(1), rows(2), &
        fx, x_edge)
    p_edge = .FALSE.
    DO i = 1, 2
      ix = rows(i)
      CALL bracket(p_table(ix,:), ny, p_value, state%iy1, state%iy2, &
          lo, hi, fp, edge)
      p_edge = p_edge .OR. edge
      sample(i) = (1.0_num - fp) * y(ix,lo) + fp * y(ix,hi)
    END DO
    value = (1.0_num - fx) * sample(1) + fx * sample(2)
    state%x = x_in
    state%y = p_value
    state%val2d = value

  END FUNCTION brem_inverse_cdf

END MODULE brem_tables
