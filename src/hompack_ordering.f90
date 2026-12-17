module hompack_ordering
!! Ordering of the unknowns of a sparse linear system that reduces the fill-in of its LU
!! factorization.

   use, intrinsic :: iso_fortran_env, only: int64
   use hompack_sparse_matrix, only: csr_matrix, transpose_pattern
   implicit none
   private

   public :: minimum_degree_order

   integer, parameter :: ALIVE = 0, MERGED = -1
      !! States of a node of the graph, besides the step at which it was eliminated.

   type :: quotient_graph
   !! Graph of the matrix during the elimination. A node is either a variable, or an element:
   !! an eliminated variable, which stands for the clique of the variables that it was
   !! connected to. The list of a variable has elements first, and then variables. The list of
   !! an element has only variables. Variables with the same connections are merged into a
   !! single one, the supervariable.
      integer :: n = 0
         !! Number of nodes.
      integer :: free = 1
         !! First unused position of `list`.
      integer, allocatable :: list(:)
         !! Lists of all nodes.
      integer, allocatable :: workspace(:)
         !! Copy of `list`, used to compress it.
      integer, allocatable :: start(:)
         !! Position in `list` of the list of each node. `Shape: (n)`.
      integer, allocatable :: length(:)
         !! Length of the list of each node; zero if it is no longer in the graph.
         !! `Shape: (n)`.
      integer, allocatable :: elements(:)
         !! Number of elements in the list of each variable. `Shape: (n)`.
      integer, allocatable :: weight(:)
         !! Number of variables in each supervariable, or zero if it has been merged or is an
         !! element. Negative if it belongs to the current element. `Shape: (n)`.
      integer, allocatable :: degree(:)
         !! Upper bound of the number of neighbors of each variable, or number of variables of
         !! each element. `Shape: (n)`.
   end type quotient_graph

   type :: degree_lists
   !! Variables sorted by degree, in doubly linked lists.
      integer :: lowest = 0
         !! Lower bound of the lowest degree.
      integer, allocatable :: head(:)
         !! First variable of each degree, or zero. `Shape: (0:n)`.
      integer, allocatable :: next(:), previous(:)
         !! Neighbors of each variable in its list, or zero. `Shape: (n)`.
   end type degree_lists

contains

   subroutine minimum_degree_order(matrix, order, ndense, stat)
   !! Find an order of elimination with the approximate minimum degree method (Amestoy, Davis
   !! and Duff, 1996), applied to the pattern of `A + A^T`.
   !!
   !! At each step, the method eliminates a variable with the fewest neighbors. Variables that
   !! are connected to a large part of the others are left to the end.
      type(csr_matrix), intent(in) :: matrix
         !! Square matrix `A`. Only its pattern is used.
      integer, intent(out), contiguous :: order(:)
         !! Unknown to eliminate at each step. `Shape: (n)`.
      integer, intent(out) :: ndense
         !! Number of dense unknowns, which are the last ones of `order`.
      integer, intent(out) :: stat
         !! Allocation status: zero on success.

      type(quotient_graph) :: graph
      type(degree_lists) :: lists
      integer, allocatable :: state(:), parent(:), hash(:), bucket(:), next_in_bucket(:), &
                              position(:)
      integer(int64), allocatable :: mark(:)
      integer(int64) :: tag
      integer :: e, i, j, k, n, nleft, p, pivot, step

      n = matrix%nrow
      ndense = 0
      call new_quotient_graph(graph, matrix, stat)
      if (stat /= 0) return
      allocate (state(n), parent(n), hash(n), bucket(n), next_in_bucket(n), lists%next(n), &
                lists%previous(n), lists%head(0:n), position(n + 2), source=0, stat=stat)
      if (stat /= 0) return
      allocate (mark(n), source=0_int64, stat=stat)
      if (stat /= 0) return

      ! Remove the dense variables from the graph
      do i = 1, n
         if (graph%length(i) <= max(16.0, 10*sqrt(real(n)))) cycle
         ndense = ndense + 1
         state(i) = n + 1
         do p = graph%start(i), graph%start(i) + graph%length(i) - 1
            j = graph%list(p)
            graph%degree(j) = graph%degree(j) - 1
         end do
         graph%weight(i) = 0
         graph%length(i) = 0
      end do
      do i = 1, n
         if (state(i) == ALIVE) call insert(lists, i, graph%degree(i))
      end do

      nleft = n - ndense
      step = 0
      tag = 0
      do while (nleft > 0)

         call pop_lowest(lists, pivot)
         step = step + 1
         state(pivot) = step
         call create_element(graph, lists, pivot, state, nleft)

         ! For each element connected to the new one, find the number of its variables that
         ! are not in the new one, 'mark - tag'
         tag = tag + 2*n + 1
         do p = graph%start(pivot), graph%start(pivot) + graph%length(pivot) - 1
            i = graph%list(p)
            do k = graph%start(i), graph%start(i) + graph%elements(i) - 1
               e = graph%list(k)
               if (graph%length(e) == 0) cycle
               if (mark(e) < tag) mark(e) = tag + graph%degree(e)
               mark(e) = mark(e) + graph%weight(i) ! the weight is negative
            end do
         end do

         call update_variables(graph, pivot, mark, tag, state, parent, hash, nleft)
         tag = tag + 2*n + 1
         call merge_variables(graph, pivot, mark, tag, state, parent, hash, bucket, &
                              next_in_bucket)
         call finish_element(graph, lists, pivot, nleft)

      end do

      ! A merged variable is eliminated right after the one that it was merged with: sort the
      ! variables by step, with the pivot of each step first
      do i = 1, n
         j = i
         do while (state(j) == MERGED)
            j = parent(j)
         end do
         ! Shorten the path for the next variables
         k = i
         do while (state(k) == MERGED)
            p = parent(k)
            parent(k) = j
            k = p
         end do
         position(state(j) + 1) = position(state(j) + 1) + 1
      end do
      position(1) = 1
      do k = 1, n + 1
         position(k + 1) = position(k) + position(k + 1)
      end do
      do i = 1, n
         if (state(i) == MERGED) cycle
         order(position(state(i))) = i
         position(state(i)) = position(state(i)) + 1
      end do
      do i = 1, n
         if (state(i) /= MERGED) cycle
         k = state(parent(i))
         order(position(k)) = i
         position(k) = position(k) + 1
      end do

   end subroutine minimum_degree_order

   subroutine new_quotient_graph(graph, matrix, stat)
   !! Create the graph of `A + A^T`, without its diagonal.
      type(quotient_graph), intent(out) :: graph
      type(csr_matrix), intent(in) :: matrix
         !! Square matrix `A`.
      integer, intent(out) :: stat
         !! Allocation status: zero on success.

      integer, allocatable :: col_ptr(:), row_ind(:), position(:), seen(:)
      integer :: i, n, p, nnz

      n = matrix%nrow
      nnz = size(matrix%col_ind)
      graph%n = n
      stat = 1
      if (2_int64*nnz + n > huge(nnz)) return
      call transpose_pattern(n, matrix%row_ptr, matrix%col_ind, col_ptr, row_ind, position, stat)
      if (stat /= 0) return
      allocate (graph%list(2*nnz + n), graph%workspace(2*nnz + n), graph%start(n), &
                graph%length(n), graph%elements(n), graph%degree(n), seen(n), source=0, &
                stat=stat)
      if (stat /= 0) return
      allocate (graph%weight(n), source=1, stat=stat)
      if (stat /= 0) return

      do i = 1, n
         graph%start(i) = graph%free
         seen(i) = i
         do p = matrix%row_ptr(i), matrix%row_ptr(i + 1) - 1
            call append(matrix%col_ind(p))
         end do
         do p = col_ptr(i), col_ptr(i + 1) - 1
            call append(row_ind(p))
         end do
         graph%length(i) = graph%free - graph%start(i)
      end do
      graph%degree = graph%length

   contains

      subroutine append(node)
      !! Add a node to the list of `i`, unless it is already there.
         integer, intent(in) :: node
         if (seen(node) == i) return
         seen(node) = i
         graph%list(graph%free) = node
         graph%free = graph%free + 1
      end subroutine append

   end subroutine new_quotient_graph

   subroutine create_element(graph, lists, pivot, state, nleft)
   !! Turn the variable `pivot` into an element, whose list has all the neighbors of the
   !! variable. The elements that `pivot` was connected to become part of the new one, and are
   !! removed. The variables of the new element get a negative weight, and leave the degree
   !! lists.
      type(quotient_graph), intent(inout) :: graph
      type(degree_lists), intent(inout) :: lists
      integer, intent(in) :: pivot
         !! Variable to eliminate.
      integer, intent(in), contiguous :: state(:)
         !! State of each node.
      integer, intent(inout) :: nleft
         !! Number of variables that are left.

      integer :: e, first, p

      nleft = nleft - graph%weight(pivot)
      if (graph%free + nleft > size(graph%list)) call compress(graph)

      graph%weight(pivot) = 0
      graph%degree(pivot) = 0
      first = graph%free
      do p = graph%start(pivot), graph%start(pivot) + graph%elements(pivot) - 1
         e = graph%list(p)
         if (graph%length(e) == 0) cycle
         call add_variables(graph%start(e), graph%start(e) + graph%length(e) - 1)
         graph%length(e) = 0
      end do
      call add_variables(graph%start(pivot) + graph%elements(pivot), &
                         graph%start(pivot) + graph%length(pivot) - 1)
      graph%start(pivot) = first
      graph%length(pivot) = graph%free - first

   contains

      subroutine add_variables(from, to)
      !! Add part of a list to the new element.
         integer, intent(in) :: from
         integer, intent(in) :: to
         integer :: i, q
         do q = from, to
            i = graph%list(q)
            if (state(i) /= ALIVE .or. graph%weight(i) <= 0) cycle
            graph%degree(pivot) = graph%degree(pivot) + graph%weight(i)
            graph%weight(i) = -graph%weight(i)
            call remove(lists, i, graph%degree(i))
            graph%list(graph%free) = i
            graph%free = graph%free + 1
         end do
      end subroutine add_variables

   end subroutine create_element

   pure subroutine update_variables(graph, pivot, mark, tag, state, parent, hash, nleft)
   !! Update the lists and the degrees of the variables of a new element. What the element
   !! already implies is removed from the lists. Variables without other neighbors are
   !! eliminated together with the pivot.
   !!
   !! On output, `degree` does not count the neighbors in the new element.
      type(quotient_graph), intent(inout) :: graph
      integer, intent(in) :: pivot
         !! New element.
      integer(int64), intent(in), contiguous :: mark(:)
         !! `tag` plus the number of variables of each element that are not in the new one.
      integer(int64), intent(in) :: tag
         !! Tag of the marks that are valid.
      integer, intent(inout), contiguous :: state(:)
         !! State of each node.
      integer, intent(inout), contiguous :: parent(:)
         !! Variable that each merged variable was merged with.
      integer, intent(inout), contiguous :: hash(:)
         !! Value that is the same for variables with the same list.
      integer, intent(inout) :: nleft
         !! Number of variables that are left.

      integer(int64) :: degree, total
      integer :: e, first, i, j, last, moved, outside, p, q

      do p = graph%start(pivot), graph%start(pivot) + graph%length(pivot) - 1
         i = graph%list(p)
         first = graph%start(i)
         last = first - 1
         degree = 0
         total = 0

         do q = first, first + graph%elements(i) - 1
            e = graph%list(q)
            if (graph%length(e) == 0) cycle
            outside = int(mark(e) - tag)
            if (outside == 0) then
               ! All its variables are in the new element
               graph%length(e) = 0
               cycle
            end if
            degree = degree + outside
            total = total + e
            last = last + 1
            graph%list(last) = e
         end do
         moved = last + 1
         do q = first + graph%elements(i), first + graph%length(i) - 1
            j = graph%list(q)
            if (state(j) /= ALIVE .or. graph%weight(j) <= 0) cycle
            degree = degree + graph%weight(j)
            total = total + j
            last = last + 1
            graph%list(last) = j
         end do

         if (degree == 0) then
            state(i) = MERGED
            parent(i) = pivot
            nleft = nleft + graph%weight(i)
            graph%degree(pivot) = graph%degree(pivot) + graph%weight(i)
            graph%weight(i) = 0
            graph%length(i) = 0
            cycle
         end if

         ! Add the new element after the others. There is room for it, because either the
         ! pivot, or an element that became part of it, has been removed from the list
         last = last + 1
         graph%list(last) = graph%list(moved)
         graph%list(moved) = pivot
         graph%elements(i) = moved - first + 1
         graph%length(i) = last - first + 1
         graph%degree(i) = int(min(int(graph%degree(i), int64), degree))
         hash(i) = int(mod(total, int(graph%n, int64))) + 1
      end do

   end subroutine update_variables

   pure subroutine merge_variables(graph, pivot, mark, tag, state, parent, hash, bucket, &
                                   next_in_bucket)
   !! Merge the variables of a new element that have the same lists, because they can be
   !! eliminated together.
      type(quotient_graph), intent(inout) :: graph
      integer, intent(in) :: pivot
         !! New element.
      integer(int64), intent(inout), contiguous :: mark(:)
         !! Workspace, with values less than `tag`.
      integer(int64), intent(inout) :: tag
         !! Last tag used in `mark`.
      integer, intent(inout), contiguous :: state(:)
         !! State of each node.
      integer, intent(inout), contiguous :: parent(:)
         !! Variable that each merged variable was merged with.
      integer, intent(in), contiguous :: hash(:)
         !! Value that is the same for variables with the same list.
      integer, intent(inout), contiguous :: bucket(:)
         !! First variable with each value of `hash`. Zero on input and output.
      integer, intent(inout), contiguous :: next_in_bucket(:)
         !! Next variable with the same value.

      integer :: i, j, k, p, previous
      logical :: same

      do p = graph%start(pivot), graph%start(pivot) + graph%length(pivot) - 1
         i = graph%list(p)
         if (graph%weight(i) == 0) cycle
         next_in_bucket(i) = bucket(hash(i))
         bucket(hash(i)) = i
      end do

      do p = graph%start(pivot), graph%start(pivot) + graph%length(pivot) - 1
         i = graph%list(p)
         if (graph%weight(i) == 0) cycle
         k = hash(i)
         i = bucket(k)
         bucket(k) = 0
         do while (i > 0)
            if (next_in_bucket(i) == 0) exit
            tag = tag + 1
            do k = graph%start(i), graph%start(i) + graph%length(i) - 1
               mark(graph%list(k)) = tag
            end do
            previous = i
            j = next_in_bucket(i)
            do while (j > 0)
               same = graph%length(i) == graph%length(j) .and. &
                      graph%elements(i) == graph%elements(j)
               do k = graph%start(j), graph%start(j) + graph%length(j) - 1
                  if (.not. same) exit
                  same = mark(graph%list(k)) == tag
               end do
               if (same) then
                  state(j) = MERGED
                  parent(j) = i
                  graph%weight(i) = graph%weight(i) + graph%weight(j)
                  graph%weight(j) = 0
                  graph%length(j) = 0
                  next_in_bucket(previous) = next_in_bucket(j)
               else
                  previous = j
               end if
               j = next_in_bucket(j)
            end do
            i = next_in_bucket(i)
         end do
      end do

   end subroutine merge_variables

   pure subroutine finish_element(graph, lists, pivot, nleft)
   !! Remove the merged variables from a new element, and put the others back in the degree
   !! lists, with a positive weight.
      type(quotient_graph), intent(inout) :: graph
      type(degree_lists), intent(inout) :: lists
      integer, intent(in) :: pivot
         !! New element.
      integer, intent(in) :: nleft
         !! Number of variables that are left.

      integer :: i, last, p

      last = graph%start(pivot) - 1
      do p = graph%start(pivot), graph%start(pivot) + graph%length(pivot) - 1
         i = graph%list(p)
         if (graph%weight(i) == 0) cycle
         graph%weight(i) = -graph%weight(i)
         graph%degree(i) = min(graph%degree(i) + graph%degree(pivot), nleft) - graph%weight(i)
         call insert(lists, i, graph%degree(i))
         last = last + 1
         graph%list(last) = i
      end do
      graph%length(pivot) = last - graph%start(pivot) + 1
      graph%free = last + 1

   end subroutine finish_element

   pure subroutine compress(graph)
   !! Move all the lists to the beginning of the storage.
      type(quotient_graph), intent(inout) :: graph

      integer :: free, i, length

      free = 1
      do i = 1, graph%n
         length = graph%length(i)
         if (length == 0) cycle
         graph%workspace(free:free + length - 1) = &
            graph%list(graph%start(i):graph%start(i) + length - 1)
         graph%start(i) = free
         free = free + length
      end do
      graph%list(1:free - 1) = graph%workspace(1:free - 1)
      graph%free = free

   end subroutine compress

   pure subroutine insert(lists, variable, degree)
   !! Add a variable to the list of its degree.
      type(degree_lists), intent(inout) :: lists
      integer, intent(in) :: variable
      integer, intent(in) :: degree

      integer :: old

      old = lists%head(degree)
      if (old > 0) lists%previous(old) = variable
      lists%next(variable) = old
      lists%previous(variable) = 0
      lists%head(degree) = variable
      lists%lowest = min(lists%lowest, degree)

   end subroutine insert

   pure subroutine remove(lists, variable, degree)
   !! Remove a variable from the list of its degree.
      type(degree_lists), intent(inout) :: lists
      integer, intent(in) :: variable
      integer, intent(in) :: degree

      integer :: next, previous

      next = lists%next(variable)
      previous = lists%previous(variable)
      if (next > 0) lists%previous(next) = previous
      if (previous > 0) then
         lists%next(previous) = next
      else
         lists%head(degree) = next
      end if

   end subroutine remove

   pure subroutine pop_lowest(lists, variable)
   !! Take a variable of the lowest degree out of the lists, which must not be empty.
      type(degree_lists), intent(inout) :: lists
      integer, intent(out) :: variable

      do while (lists%head(lists%lowest) == 0)
         lists%lowest = lists%lowest + 1
      end do
      variable = lists%head(lists%lowest)
      call remove(lists, variable, lists%lowest)

   end subroutine pop_lowest

end module hompack_ordering
