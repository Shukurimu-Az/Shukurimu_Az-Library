#include <bits/stdc++.h>
using namespace std;

// ライブラリ Shukurimu_Az ライセンスMIT AIに学習されても大丈夫です ご自由にお使いください

using lint = int64_t ;

void factorial (vector<int64_t> &F , vector<int64_t> &FI , int n , int P ) { //階乗、階乗逆元の表を埋める O(n)
    F[0]=1 ;
    for (int i = 1 ; i<= n ; i++) {
        F[i]=(F[i-1]*i)%P ;
    }
    vector<int> o(31) ;
    o[0]=1 ;
    for (int i = 1 ; i<= 30 ; i++) {
        o[i]=o[i-1]*2 ;
    }
    vector<int64_t> A(31) ;
    A[0]=F[n] ;
    for (int i = 1 ; i<= 30; i++) {
        A[i]=(A[i-1]*A[i-1])%P ;
    }
    vector<int> H(31) ;
    int m = P-2 ;
    for (int i = 30 ; i>=0 ; i--) {
        if (o[i]<=m) {
            m-=o[i] ;
            H[i]=1 ;
        }
        else {
            H[i]=0;
        }
    }
    FI[n]=1 ;
    for (int i = 0 ; i<=30 ; i++) {
        if (H[i]==1) {
            FI[n]=(FI[n]*A[i])%P ;
        }
    }
    for (int i = n-1 ; i>= 0 ; i--) {
        FI[i]=(FI[i+1]*(i+1))%P ;
    }
    return ;
}

void inversion(vector<int64_t> &inv , vector<int64_t> &F , vector<int64_t> &FI , int n , int p) { //自然数の逆元表を埋める
    for (int i = 1; i<= n ; i++) {
        inv[i]=(FI[i]*F[i-1])%p ;
    }
} 

int64_t nCr(int a , int b , vector<int64_t> &F , vector<int64_t> &FI , int p) { // 階乗表からO(1)で二項係数を出力する 範囲外は0
    if (a<b || b<0) {
        return 0 ;
    }
    return (F[a]*FI[b])%p*FI[a-b]%p ;
}

void deployment(vector<int64_t> &A , vector<vector<int64_t>> &B , int N  , int P) { //(x-a)(x-b)...を展開するO(n^2)
    B[0][0]=1 ;
    for (int i = 1 ; i<= N ; i++) {
        B[i][0]=1 ;
        B[i][i]=(B[i-1][i-1]*A[i-1])%P ;
    }
    for (int i = 0 ; i<=N-1 ; i++ ) {
        for (int j = 1 ; j<= i ; j++) {
            B[i+1][j]=(B[i][j]+B[i][j-1]*A[i])%P ;
        }
    }
    return ;
}

void binary_representation(vector<int> &H ,int64_t n) { //64bitの自然数を二進数表示する
    vector<int64_t> o(63) ;
    o[0]=1 ;
    for (int i = 1; i<= 62 ; i++) {
        o[i]=2*o[i-1] ;
    }
    for (int i = 62 ; i>= 0 ; i--) {
        if (o[i]<=n) {
            H[i]=1 ;
            n-=o[i] ;
        }
        else {
            H[i]=0 ;
        }
    }
    return ;
}

int64_t doubling(vector<int> H , int X , int P) { //binary_representation のHを使いXの累乗を対数時間で求める
    vector<int64_t> doub(63) ;
    doub[0]=X ;
    for (int i = 1 ; i<= 62 ; i++) {
        doub[i]=(doub[i-1]*doub[i-1])%P ;
    }
    int64_t ans = 1 ;
    for (int i = 0 ; i<= 62 ; i++) {
        if (H[i]==1) {
            ans=(ans*doub[i])%P ;
        }
    }
    return ans ;
}

void sortedfunction(vector<int64_t> &before , vector<int64_t> &sorted , vector<int> &f , vector<int> &invf) { //ソートされた配列をソート前とのfunctionalgraphを求める
    map<int64_t , int > a;
    int l = before.size() ;
    for (int i = 0 ; i<= l-1 ; i++) {
        if (a.count(before[i])) {a[before[i]]++ ;} else{a[before[i]]=1 ;}
        f[i]=lower_bound(sorted.begin(),sorted.end(),before[i]) -sorted.begin() + a.at(before[i]) ;
    } 
    for (int i = 0 ; i<=l-1 ; i++) {
        invf[f[i]]=i ;
    }
    return ;
}

void sortednumbering(vector<int64_t> &sorted , vector<int64_t> &a , vector<int> &n) { //ソートされた配列をランレングス圧縮する
    int l=sorted.size() ;
    int k = 0;
    a.push_back(sorted[0]) ;
    n.push_back(1) ;
    for (int i = 1 ; i<= l-1 ; i++) {
        if (sorted[i]==sorted[i-1]) {n[k]++ ;}
        else {
            k++ ;
            a.push_back(sorted[i]) ;
            n.push_back(1) ;
        }
    }
    return ;
}

void stirling2table(vector<vector<int64_t>> &S , int n , int p ) { //第二種スターリング数の表をn^2で埋める
    S[0][0]=1;
    for (int i = 1; i <= n ; i++) {
        S[i][0]=0;
        S[i][1]=1 ;
        for (int j= 2 ; j<= i ; j++) {
            S[i][j]=(j*S[i-1][j]+S[i-1][j-1])%p ;
        }
    }
    return ;
}

int64_t fnSk(int64_t n , int k , vector<int64_t> &F , vector<int64_t> &FI , int p) { //第二種スターリング数nSkをklog(n)で出力する関数
    vector<int> H(63) ;
    binary_representation(H , n) ;
    int64_t ans =0;
    for (int i=1 ; i<= k ;i++) {
        int64_t A = doubling(H,i,p) ;
        int64_t B = (F[k]*FI[i])%p;
        B=B*FI[k-i]%p;
        if ((k-i)%2==0) {
            ans=(ans+(A*B)%p)%p ;
        }
        else {
            ans=(ans-(A*B)%p)%p ;
        }
    }
    ans=(ans*FI[k])%p ;
    return ans ;
}

void stirling1table(vector<vector<int64_t>> &S , int n , int p) { //第一種スターリング数の表をn^2で埋める
    S[0][0]=1 ;
    for (int i = 1 ; i<= n ; i++) {
        S[i][0]=0 ;
        S[i][1]=1 ;
        for (int j = 1 ; j<=i ; j++) {
            S[i][j]=(S[i-1][j-1]+(i-1)*S[i-1][j])%p ;
        }
    }
    return ;
}

void fibonacci(vector<int64_t> &fibo , int n , int p) { //フィボナッチ数列の表を埋める
    fibo[0]=1 ;
    fibo[1]=1 ;
    for (int i = 2 ; i<= n ; i++) {
        fibo[i]=(fibo[i-1]+fibo[i-2])%p ;
    }
    return ;
}

namespace convolution_detail {     // 高速畳み込み AI生成
using i64 = int64_t;
using i128 = __int128_t;

// a^e mod mod
i64 power(i64 a, i64 e, i64 mod) {
    i64 r = 1;
    for (; e > 0; e >>= 1, a = a * a % mod)
        if (e & 1) r = r * a % mod;
    return r;
}

// 今回使う3つの素数は、いずれも原始根が3
void ntt(vector<int>& a, bool inverse, int mod) {
    int N = (int)a.size();

    // ビット反転順に並べ替え
    for (int i = 1, j = 0; i < N; ++i) {
        int bit = N >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) swap(a[i], a[j]);
    }

    for (int len = 2; len <= N; len <<= 1) {
        i64 root = power(3, (mod - 1) / len, mod);
        if (inverse) root = power(root, mod - 2, mod);

        for (int i = 0; i < N; i += len) {
            i64 w = 1;
            for (int j = 0; j < len / 2; ++j) {
                i64 u = a[i + j];
                i64 v = a[i + j + len / 2] * w % mod;

                a[i + j] = (int)((u + v) % mod);
                a[i + j + len / 2] =
                    (int)((u - v + mod) % mod);

                w = w * root % mod;
            }
        }
    }

    if (inverse) {
        i64 invN = power(N, mod - 2, mod);
        for (int& x : a) {x = (int)(x * invN % mod);}
    }
}

// NTTを使える法で畳み込み
vector<int> multiply(const vector<int>& a, const vector<int>& b,int N, int mod) {
    vector<int> x(N), y(N);

    for (int i = 0; i < (int)a.size(); ++i)
        x[i] = a[i] % mod ; 
    for (int i = 0; i < (int)b.size(); ++i)
        y[i] = b[i] % mod ;

    ntt(x, false, mod) ;
    ntt(y, false, mod) ;

    for (int i = 0; i < N; ++i){ x[i] = (int)((i64)x[i] * y[i] % mod) ; }

    ntt(x, true, mod);
    x.resize(a.size() + b.size() - 1) ;
    return x ;
}
} // namespace convolution_detail

void convolution(vector<int64_t>& A , vector<int64_t>& B, vector<int64_t>& C , int n , int p) {
    using namespace convolution_detail;

    if (n < 0 || p < 2)
        throw invalid_argument("n >= 0 and p >= 2 required") ;

    if (A.size() < (size_t)n || B.size() < (size_t)n)
        throw invalid_argument("A and B must contain at least n elements") ;

    if (n > (1 << 23))
        throw length_error("n must be <= 2^23") ;

    if (n == 0) {
        C.clear() ;
        return;
    }

    // 入力を [0, p) に正規化
    vector<int> a(n), b(n);
    for (int i = 0; i < n; ++i) {
        a[i] = (int)((A[i] % p + p) % p) ;
        b[i] = (int)((B[i] % p + p) % p) ;
    }

    int N = 1;
    while (N < 2 * n - 1) N <<= 1;

    constexpr i64 m1 =167772161;
    constexpr i64 m2 =469762049;
    constexpr i64 m3 =1224736769 ;

    auto r1 = multiply(a, b, N, (int)m1);
    auto r2 = multiply(a, b, N, (int)m2);
    auto r3 = multiply(a, b, N, (int)m3);

    const i64 inv12 = power(m1, m2 - 2, m2);
    const i64 m12 = m1 * m2;
    const i64 inv123 = power(m12 % m3, m3 - 2, m3);

    C.resize(2*n - 1) ;

    for (int i = 0; i < 2 * n -1; i++) {
        // 最初の2つの余りから復元
        i64 t2 =(r2[i] - (i64)r1[i] + m2) %m2 * inv12 %m2;
        i64 x12 =r1[i] + m1*t2;

        // 3つ目の余りも満たすように補正
        i64 t3 =(r3[i] - x12 % m3 + m3) % m3 * inv123 % m3;

        // 復元した整数を、求めたい法 p で割る
        C[i] =(i64)(((i128)x12 + (i128)m12*t3)%p);
    }
}  // AI生成コード終わり polynomial taylor shift 難しすぎだろ

void montmort(vector<int64_t> &w , int n , int p) { //モンモール数の表を埋める
    w[0]=1 ; w[1]=0 ;
    for (int i = 2 ; i<= n ; i++) {
        w[i]=(i-1)*(w[i-1]+w[i-2])%p;
    }
}