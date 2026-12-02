function x = thomas_tridiagonal(lower, main, upper, rhs)
%THOMAS_TRIDIAGONAL Solve a tridiagonal linear system in O(n) operations.
%
%   LOWER contains the n-1 subdiagonal entries, MAIN the n diagonal
%   entries, UPPER the n-1 superdiagonal entries, and RHS the right-hand
%   side. This implementation follows the standard Thomas algorithm given
%   in Anderson's Appendix A and is used here for the implicit BDF2 system.

main = main(:);
rhs = rhs(:);
lower = lower(:);
upper = upper(:);
n = numel(main);

if numel(rhs) ~= n || numel(lower) ~= max(n - 1, 0) || ...
        numel(upper) ~= max(n - 1, 0)
    error('ThomasAlgorithm:DimensionMismatch', ...
        'Tridiagonal vectors have incompatible dimensions.');
end

if n == 0
    x = zeros(0, 1);
    return;
end

modifiedUpper = zeros(max(n - 1, 0), 1);
modifiedRhs = zeros(n, 1);

pivot = main(1);
if abs(pivot) <= eps(max(1, abs(main(1))))
    error('ThomasAlgorithm:ZeroPivot', 'Zero pivot encountered at row 1.');
end

if n > 1
    modifiedUpper(1) = upper(1)/pivot;
end
modifiedRhs(1) = rhs(1)/pivot;

for i = 2:n
    pivot = main(i) - lower(i - 1)*modifiedUpper(i - 1);
    if abs(pivot) <= eps(max(1, abs(main(i))))
        error('ThomasAlgorithm:ZeroPivot', ...
            'Zero pivot encountered at row %d.', i);
    end

    if i < n
        modifiedUpper(i) = upper(i)/pivot;
    end
    modifiedRhs(i) = (rhs(i) - lower(i - 1)*modifiedRhs(i - 1))/pivot;
end

x = zeros(n, 1);
x(n) = modifiedRhs(n);
for i = n-1:-1:1
    x(i) = modifiedRhs(i) - modifiedUpper(i)*x(i + 1);
end

end
