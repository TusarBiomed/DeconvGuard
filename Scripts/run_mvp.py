import jax.numpy as jnp
import numpyro
import numpyro.distributions as dist

def dmm_model(counts, model_matrix, init_W):
    """
    counts: (S, G) int array
    model_matrix: (S, R) float array
    init_W: (R, G, K) float array, prior mean from scRNA reference
    """
    S, G = counts.shape
    R = model_matrix.shape[1]
    K = init_W.shape[2]

    # W: expression parameters, prior centered on scRNA reference
    W = numpyro.sample("W", dist.Normal(
        jnp.array(init_W),  # prior mean
        jnp.ones_like(init_W) * 0.1  # prior sd, tunable
    ))

    # H: log-abundances
    H = numpyro.sample("H", dist.Normal(
        jnp.zeros((K, S)),
        jnp.ones((K, S)) * 0.1
    ))

    # Construct alpha: (S, G)
    # W * model_matrix: (S, R, G, K) -> sum over R -> (S, G, K)
    W_eff = jnp.einsum("rgk,sr->sgk", W, model_matrix)
    W_eff = jnp.exp(W_eff)  # (S, G, K)

    H_exp = jnp.exp(H).T  # (S, K)
    alpha = jnp.einsum("sgk,sk->sg", W_eff, H_exp)  # (S, G)

    # Dirichlet-Multinomial log-likelihood:
    alpha_sum = alpha.sum(axis=-1)  # (S,)
    counts_sum = counts.sum(axis=-1)  # (S,)

    loglik = jnp.sum(
        jax.scipy.special.gammaln(alpha_sum)
        - jax.scipy.special.gammaln(alpha_sum + counts_sum)
        + jnp.sum(
            jax.scipy.special.gammaln(alpha + counts)
            - jax.scipy.special.gammaln(alpha),
            axis=-1
        )
    )

    numpyro.factor("dm_loglik", loglik)