typedef long long LONGLONG;

int fits_hdecompress(
    unsigned char *input,
    long insize,
    int smooth,
    int *a,
    int na,
    int *ny,
    int *nx,
    int *scale,
    int *status
);
int fits_hdecompress64(
    unsigned char *input,
    long insize,
    int smooth,
    LONGLONG *a,
    int na,
    int *ny,
    int *nx,
    int *scale,
    int *status
);
