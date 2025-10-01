function D = compute_LGL_Dmatrix(x)
% Returns the differentiation matrix D on Legendre-Gauss-Lobatto nodes x
N = length(x) - 1;
D = zeros(N+1, N+1);
c = [2; ones(N-1,1); 2] .* (-1).^(0:N)';
for i = 1:N+1
    for j = 1:N+1
        if i ~= j
            D(i,j) = c(i) / c(j) / (x(i) - x(j));
        end
    end
end
D(logical(eye(N+1))) = 0; % zero diagonal first
D(1,1)     = -(N*(N+1))/4;
D(end,end) =  (N*(N+1))/4;
end
