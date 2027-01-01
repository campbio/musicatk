# Retrieve model from a musica or result collection object

Extract the
[`result_model`](https://campbio.github.io/musicatk/reference/result_model-class.md)
object from the
[`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
or
[`result_collection`](https://campbio.github.io/musicatk/reference/result_collection-class.md)
object that contains the model.

## Usage

``` r
get_model(x, ...)

# S4 method for class 'musica'
get_model(x, result, modality, model)

# S4 method for class 'result_collection'
get_model(x, modality, model)
```

## Arguments

- x:

  A
  [`musica`](https://campbio.github.io/musicatk/reference/musica-class.md)
  or
  [`result_collection`](https://campbio.github.io/musicatk/reference/result_collection-class.md)
  object.

- ...:

  Other inputs

- result:

  The name of the result_list entry.

- modality:

  The modality.

- model:

  The name of the model.

## Value

A
[`result_model`](https://campbio.github.io/musicatk/reference/result_model-class.md)
object

## Examples

``` r
data(res)
get_model(res, "result", "SBS96", "res")
#> An object of class "result_model"
#> Slot "signatures":
#>           Signature1   Signature2   Signature3
#> C>A_ACA 3.658827e-03 4.067783e-02 2.838751e-20
#> C>A_ACC 1.782892e-03 2.706428e-02 1.280063e-03
#> C>A_ACG 2.755508e-03 2.152001e-02 2.838751e-20
#> C>A_ACT 2.736339e-03 2.393109e-02 2.838751e-20
#> C>A_CCA 7.152899e-03 1.516476e-01 2.473443e-03
#> C>A_CCC 2.251256e-11 5.347109e-02 1.430181e-11
#> C>A_CCG 2.543302e-03 2.405856e-02 6.344663e-04
#> C>A_CCT 3.668130e-20 4.303931e-02 1.248059e-03
#> C>A_GCA 2.690019e-03 6.860095e-02 1.252827e-03
#> C>A_GCC 4.402086e-03 3.599349e-02 6.332373e-04
#> C>A_GCG 1.830303e-03 2.073717e-02 2.838751e-20
#> C>A_GCT 1.585845e-03 2.173604e-02 6.132355e-04
#> C>A_TCA 2.544461e-02 3.984823e-02 6.284313e-04
#> C>A_TCC 1.621737e-02 3.753408e-02 1.871749e-03
#> C>A_TCG 7.147450e-03 1.682502e-02 6.298524e-04
#> C>A_TCT 1.193549e-02 3.420019e-02 2.838751e-20
#> C>G_ACA 1.824239e-03 3.184831e-03 6.142543e-12
#> C>G_ACC 1.753384e-03 4.843269e-03 2.984198e-12
#> C>G_ACG 3.668130e-20 3.936516e-03 1.245847e-03
#> C>G_ACT 8.966904e-04 2.363090e-03 6.335193e-04
#> C>G_CCA 4.518907e-03 6.402576e-03 2.838751e-20
#> C>G_CCC 2.675112e-03 5.561592e-03 1.256197e-03
#> C>G_CCG 1.836030e-03 3.174466e-03 6.378981e-12
#> C>G_CCT 2.774204e-03 5.542055e-03 1.440024e-12
#> C>G_GCA 5.305555e-03 8.903365e-03 2.838751e-20
#> C>G_GCC 3.644730e-03 3.978730e-03 4.258135e-12
#> C>G_GCG 3.668130e-20 7.945983e-03 6.288471e-04
#> C>G_GCT 4.519730e-03 5.603776e-03 1.215468e-13
#> C>G_TCA 1.160972e-01 8.877622e-03 6.010332e-04
#> C>G_TCC 3.909822e-02 5.450391e-03 1.268251e-03
#> C>G_TCG 1.550023e-02 2.335817e-03 6.178705e-12
#> C>G_TCT 1.645082e-01 7.819175e-03 5.905995e-12
#> C>T_ACA 6.353689e-03 4.789683e-03 2.540682e-12
#> C>T_ACC 2.137704e-03 2.318835e-03 2.575454e-02
#> C>T_ACG 1.272285e-02 1.026286e-02 1.281421e-03
#> C>T_ACT 2.552128e-03 5.442731e-03 5.645695e-03
#> C>T_CCA 1.485081e-02 8.431230e-03 8.019113e-02
#> C>T_CCC 1.705822e-10 1.785413e-03 1.221826e-01
#> C>T_CCG 1.109693e-02 1.100292e-02 2.409762e-02
#> C>T_CCT 6.406336e-03 1.454191e-02 8.298994e-02
#> C>T_GCA 7.274937e-03 4.679086e-03 1.882393e-03
#> C>T_GCC 4.061969e-03 6.712198e-03 2.055753e-02
#> C>T_GCG 7.179121e-03 8.603159e-03 3.803822e-03
#> C>T_GCT 4.150729e-03 7.518040e-03 1.326168e-02
#> C>T_TCA 1.900951e-01 3.965883e-03 9.439235e-02
#> C>T_TCC 5.500851e-02 7.598668e-03 2.692897e-01
#> C>T_TCG 5.412124e-02 2.414506e-03 1.074784e-01
#> C>T_TCT 9.799364e-02 6.025796e-03 8.045257e-02
#> T>A_ATA 9.282357e-04 1.578249e-03 9.510906e-12
#> T>A_ATC 3.752618e-03 6.248656e-04 1.255555e-03
#> T>A_ATG 2.690104e-03 6.414060e-03 2.838751e-20
#> T>A_ATT 9.012896e-04 4.739028e-03 6.442768e-04
#> T>A_CTA 7.164658e-04 7.350940e-03 2.838751e-20
#> T>A_CTC 2.657095e-03 1.040557e-02 6.236463e-04
#> T>A_CTG 6.153980e-03 1.131764e-02 6.269038e-04
#> T>A_CTT 9.020991e-04 7.155859e-03 6.266728e-04
#> T>A_GTA 1.829927e-03 6.372136e-03 2.838751e-20
#> T>A_GTC 8.933378e-04 6.358316e-03 6.320853e-04
#> T>A_GTG 4.538383e-03 9.510883e-03 1.255672e-03
#> T>A_GTT 3.668130e-20 3.111074e-03 1.266510e-03
#> T>A_TTA 8.307550e-04 3.252253e-03 6.085076e-04
#> T>A_TTC 3.668130e-20 2.363371e-03 6.258872e-04
#> T>A_TTG 2.745132e-03 3.160634e-03 6.122150e-04
#> T>A_TTT 3.668130e-20 7.431039e-04 1.849273e-03
#> T>C_ATA 3.663090e-03 4.760666e-03 2.985392e-12
#> T>C_ATC 9.134640e-04 2.389310e-03 7.704951e-12
#> T>C_ATG 2.604308e-03 1.037019e-02 1.890574e-03
#> T>C_ATT 8.799357e-04 3.936557e-03 1.264357e-03
#> T>C_CTA 1.799289e-03 1.590818e-03 6.175351e-04
#> T>C_CTC 2.690708e-03 1.519494e-03 1.284896e-03
#> T>C_CTG 3.627635e-03 8.734095e-03 6.389208e-04
#> T>C_CTT 1.714899e-03 1.543115e-03 3.119921e-03
#> T>C_GTA 1.792350e-03 3.946485e-03 1.253845e-03
#> T>C_GTC 1.830446e-03 2.381299e-03 7.560989e-12
#> T>C_GTG 1.705116e-03 4.825703e-03 1.853068e-03
#> T>C_GTT 1.794487e-03 1.101720e-03 1.123403e-02
#> T>C_TTA 1.782692e-03 7.184084e-04 1.287265e-03
#> T>C_TTC 3.668130e-20 2.271329e-03 2.503151e-03
#> T>C_TTG 3.668130e-20 1.554545e-03 1.236593e-03
#> T>C_TTT 3.668130e-20 2.357580e-03 1.232849e-03
#> T>G_ATA 9.423557e-04 7.677603e-04 1.117650e-11
#> T>G_ATC 8.609021e-04 3.752597e-20 1.236352e-03
#> T>G_ATG 9.170094e-12 3.752597e-20 6.025889e-04
#> T>G_ATT 3.668130e-20 7.797520e-04 6.164245e-04
#> T>G_CTA 1.822001e-03 3.752597e-20 5.984322e-04
#> T>G_CTC 3.668130e-20 7.101562e-04 1.271562e-03
#> T>G_CTG 2.654974e-11 2.394228e-03 2.303878e-11
#> T>G_CTT 2.729086e-11 7.980760e-04 2.486886e-11
#> T>G_GTA 3.590390e-11 3.082655e-11 2.520417e-11
#> T>G_GTC 9.078694e-04 3.752597e-20 1.222859e-11
#> T>G_GTG 3.668130e-20 1.596152e-03 3.012944e-03
#> T>G_GTT 1.791973e-03 3.752597e-20 6.183629e-04
#> T>G_TTA 9.078694e-04 3.752597e-20 6.025889e-04
#> T>G_TTC 8.843857e-04 3.752597e-20 6.181759e-04
#> T>G_TTG 9.109414e-04 1.593451e-03 9.079143e-12
#> T>G_TTT 1.792776e-03 3.752597e-20 6.178304e-04
#> 
#> Slot "exposures":
#>            TCGA-95-7944-01A-11D-2184-08 TCGA-95-7562-01A-11D-2238-08
#> Signature1                 2.538593e+02                   0.08926626
#> Signature2                 1.084786e-07                 371.48049667
#> Signature3                 7.140689e+00                  19.43023708
#>            TCGA-92-8065-01A-11D-2244-08 TCGA-91-6830-01A-11D-1945-08
#> Signature1                 2.758891e+02                 2.101245e+02
#> Signature2                 7.980659e-11                 5.875514e+00
#> Signature3                 8.110921e+00                 1.343306e-12
#>            TCGA-55-A48Y-01A-11D-A24D-08 TCGA-44-6774-01A-21D-1855-08
#> Signature1                 3.572515e+02                     1.860827
#> Signature2                 1.355599e-12                   288.648253
#> Signature3                 1.074849e+01                     6.490919
#>            TCGA-44-2655-01A-01D-1553-08 TCGA-22-5472-01A-01D-1632-08
#> Signature1                     5.355163                 1.236651e+00
#> Signature2                   170.301792                 4.267633e+02
#> Signature3                     6.343045                 2.674255e-05
#>            TCGA-BF-A1PX-01A-12D-A19A-08 TCGA-EB-A3XD-01A-22D-A23B-08
#> Signature1                 1.071552e-01                 1.429562e-07
#> Signature2                 1.736693e-12                 9.331443e-07
#> Signature3                 3.528928e+02                 3.670000e+02
#>            TCGA-EB-A41B-01A-11D-A24R-08 TCGA-ER-A3PL-06A-11D-A23B-08
#> Signature1                 3.633380e+00                 1.736813e-12
#> Signature2                 1.733663e-12                 1.099391e-06
#> Signature3                 4.493666e+02                 4.140000e+02
#> 
#> Slot "num_signatures":
#> [1] 3
#> 
#> Slot "other_parameters":
#> List of length 0
#> 
#> Slot "credible_intervals":
#> List of length 0
#> 
#> Slot "metrics":
#> List of length 0
#> 
#> Slot "umap":
#> <0 x 0 matrix>
#> 
#> Slot "model_id":
#> [1] "res"
#> 
#> Slot "modality":
#> [1] "SBS96"
#> 
```
