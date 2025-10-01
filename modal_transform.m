function u_hat = modal_transform(u, x_ref, w)
    N = length(u) - 1;
    u_hat = zeros(N+1, 1);
    for n = 0:N
        Pn = legendreP(n, x_ref);
        u_hat(n+1) = sum(w .* u .* Pn);    % Quadrature projection
    end
end
