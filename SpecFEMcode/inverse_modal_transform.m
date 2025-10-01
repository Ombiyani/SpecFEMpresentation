function u = inverse_modal_transform(u_hat, x_ref)
    N = length(u_hat) - 1;
    u = zeros(N+1, 1);
    for n = 0:N
        Pn = legendreP(n, x_ref);
        u = u + u_hat(n+1) * Pn;
    end
end
