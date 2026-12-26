//https://github.com/Shukurimu-Az/Shukurimu_Az-Library/blob/main/library.cpp
#include <bits/stdc++.h>
#include <atcoder/all>
using namespace std;
using namespace atcoder;

using int64 = int64_t ;
using int128 = __int128_t ;
using huge = long long ;
#define enter cout<<"\n"
#define flash cout<<""<<endl
#define binom(x,y) nCr(x,y,F,FI,p)
#define fact_set(n,p) vector<huge>F(n+1);vector<huge>FI(n+1);factorial(F,FI,n,p)

void factorial (vector<long long> &F , vector<long long> &FI , int n , int P ) { //階乗、階乗逆元の表を埋める O(n)
    F[0]=1 ;
    for (int i = 1 ; i<= n ; i++) {
        F[i]=(F[i-1]*i)%P ;
    }
    vector<int> o(31) ;
    o[0]=1 ;
    for (int i = 1 ; i<= 30 ; i++) {
        o[i]=o[i-1]*2 ;
    }
    vector<long long> A(31) ;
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

void inversion(vector<long long> &inv , vector<long long> &F , vector<long long> &FI , int n , int p) { //自然数の逆元表を埋める
    for (int i = 1; i<= n ; i++) {
        inv[i]=(FI[i]*F[i-1])%p ;
    }
} 

long long nCr(int a , int b , vector<long long> &F , vector<long long> &FI , int p) { // 階乗表からO(1)で二項係数を出力する 範囲外は0
    if (a<b || b<0) {
        return 0 ;
    }
    return (F[a]*FI[b])%p*FI[a-b]%p ;
}

void deployment(vector<long long> &A , vector<vector<long long>> &B , int N  , int P) { //(x-a)(x-b)...を展開するO(n^2)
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

vector<long long> deployment_re(vector<vector<long long>> &A , int p) {
    int l = A.size() ;
    if (l==1) {
        return A.at(0); 
    }
    else if (l>=2) {
        vector<vector<long long>> X;
        vector<vector<long long>> Y;
        int med=floor((l-1)/2) ;
        for (int i = 0 ; i<=med ; i++) {
            X.push_back(A.at(i)) ;
        }
        for (int i = med+1 ; i<=l-1 ; i++) {
            Y.push_back(A.at(i)) ;
        } 
        vector<long long> ZX=deployment_re(X,p) ;
        vector<long long> ZY=deployment_re(Y,p) ;
        vector<long long> ans=convolution<998244353>(ZX,ZY) ;
        return ans ;
    }
    vector<long long> dddd(1) ;
    return dddd;
}

vector<long long> deploy(vector<long long> &A , int p) {
    int l = A.size() ;
    vector<vector<long long>> B(l,vector<long long> (2)) ;
    for (int i = 0 ;i<=l-1 ; i++) {
        B[i][0]=1 ;
        B[i][1]=A[i] ;
    }
    return deployment_re(B,p) ;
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

void sortedfunction(vector<long long> &before , vector<long long> &sorted , vector<int> &f , vector<int> &invf) { //ソートされた配列をソート前とのfunctionalgraphを求める
    map<long long , int > a;
    int l = before.size() ;
    for (int i = 0 ; i<= l-1 ; i++) {
        if (a.count(before[i])) {a[before[i]]++ ;} else{a[before[i]]=1 ;}
        f[i]=lower_bound(sorted.begin(),sorted.end(),before[i]) -sorted.begin() + a.at(before[i])-1 ;
    } 
    for (int i = 0 ; i<=l-1 ; i++) {
        invf[f[i]]=i ;
    }
    return ;
}

void sortednumbering(vector<long long> &sorted , vector<long long> &a , vector<long long> &n) { //ソートされた配列をランレングス圧縮する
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

void stirling1table(vector<vector<long long>> &S , int n , int p) { //第一種スターリング数の表をn^2で埋める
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

void montmort(vector<int64_t> &w , int n , int p) { //モンモール数の表を埋める
    w[0]=1 ; w[1]=0 ;
    for (int i = 2 ; i<= n ; i++) {
        w[i]=(i-1)*(w[i-1]+w[i-2])%p;
    }
}

void combination(vector<vector<long long>> &C , int n , int p) {
    for (int i = 0 ; i<=n ; i++) {
        C[i][0]=1;
        for (int j = 1 ; j<= i ; j++) {
            C[i][j]=(C[i-1][j-1]+C[i-1][j])%p;
        }
    }
}

int64_t euclid(int64_t A,int64_t B) {  //ユークリッドの互除法で最大公約数を出力する
    int64_t L ;
    int64_t S ;
    L=max(A,B) ;
    S=min(A,B) ;
    while (L%S!=0) {
        int64_t t ;
        t=L%S ;
        L=S ;
        S=t ;
    }
    return S ;
}

void pfactorization(int64_t n ,vector<int64_t> &ph) { // 一つの数を素因数分解する※非効率O(sqrt(n))
    int64_t a=2 ;
    while (n>1) {
        if (n%a==0) {
            ph.push_back(a) ;
            n=n/a ; 
        }
        else {
            a++ ;
        }
    }
}

void euclidvector(int64_t A,int64_t B , vector<int64_t> &H ,vector<int64_t> &Hn) { //ユークリッドの互除法で出てきた数を記録する
    int64_t L ;
    int64_t S ;
    L=max(A,B) ;
    S=min(A,B) ;
    H.push_back(L) ;
    H.push_back(S) ;
    Hn.push_back(0) ;
    Hn.push_back(floor(L/S)) ;
    while (L%S!=0) {
        int64_t t ;
        t=L%S ;
        L=S ;
        S=t ;
        H.push_back(S) ;
        Hn.push_back(floor(L/S));
    }
}

void Dq(vector<int64_t> &H, vector<int64_t> &Hn , vector<int64_t> &ans) { //一次不定方程式を解く euclidvector で得た配列が必要
    int l = H.size() ;
    int64_t A ;
    int64_t B ;
    A=1 ;
    B=-Hn[l-2] ;
    for (int i = l-2 ; i>=2 ; i-- ) {
        int64_t C ;
        C=A-B*Hn[i-1] ;
        A=B ;
        B=C ;
    }
    ans[0]=A ;
    ans[1]=B ;
}

void order(int64_t a , int64_t n , vector<int64_t> &ord , int p) { //a^nまでの表を埋める
    ord.push_back(1) ;
    for (int i = 1 ; i<= n ; i++) {
        int64_t A ;
        A=ord[i-1]*a%p;
        ord.push_back(A) ;
    }
}

vector<long long> poly_shift(vector<long long> &A , long long c ,vector<long long> &F , vector<long long> &FI) {
    int p = 998244353 ;
    int l=A.size()-1 ;
    vector<long long> Fa(l+1);
    for (int i =0 ; i<= l ; i++) {
        Fa[i]=FI[i] ;
    }
    long long X=1 ;
    for (int i = 0 ; i<= l ; i++) {
        Fa[i]=Fa[i]*X%p ;
        X=X*c%p;
    }
    vector<long long> B(l+1) ;
    for (int i = 0 ; i<=l ; i++) {
        B[i]=F[l-i]*A[l-i]%p;
    }
    vector<long long> conv=convolution<998244353>(B,Fa) ;
    vector<long long> ans(conv.begin(),conv.begin()+l+1) ;
    reverse(ans.begin(),ans.end()) ;
    for (int i = 0 ; i<=l ;i++) {
        ans[i]=ans[i]*FI[i]%p ;
    }
    return ans ;
}

vector<long long> stir1(int n ,vector<long long> &F , vector<long long> &FI) {
    int p =998244353 ;
    vector<long long> ans ;
    if (n<=3) {
        if (n==3) {
            ans.push_back(0);ans.push_back(2);ans.push_back(3);ans.push_back(1);
        }
        else if(n==2) {
            ans.push_back(0);ans.push_back(1);ans.push_back(1);
        }
        else if (n==1) {
            ans.push_back(0);ans.push_back(1);
        }
        else {
            ans.push_back(1);
        }
    }
    else {
        vector<long long> X =stir1(floor((n-2)/2)+1,F,FI) ;
        vector<long long> Y ;
        if ((n-1)%2==0) {
            long long c=floor((n-2)/2)+2 ;
            Y=poly_shift(X,c,F,FI) ;
            vector<long long> Z(X.size()+1) ;
            for (int i = 0 ; i<=X.size()-1 ; i++) {
                Z[i]=(c-1)*X[i]%p ;
            }
            for (int i = 1; i <= X.size() ; i++) {
                Z[i]=(Z[i]+X[i-1])%p ;
            }
            ans=convolution<998244353>(Y,Z) ;
        }
        else {
            long long c=floor((n-2)/2)+1 ;
            Y=poly_shift(X,c,F,FI) ;
            ans=convolution<998244353>(X,Y) ;
        }
    }
    return ans ;
}

vector<long long> combo(vector<vector<long long>> &G , int s , int g) {
    vector<long long> ans ;
    if (s==g) {
        ans=G.at(s) ;
    }
    else if (s+1==g) {
        ans=convolution<998244353>(G.at(s),G.at(g)) ;
    }
    else {
        int mid=floor((s+g)/2) ;
        ans=convolution<998244353>(combo(G,s,mid),combo(G,mid+1,g)) ;
    }
    return ans ;
}

void tree_point(vector<int> &a , vector<int> &b ,vector<vector<int>> &vc ) {
    int n =a.size() ;
    for (int i = 0 ; i<= n-1 ; i++) {
        vc.at(a[i]-1).push_back(b[i]) ;
        vc.at(b[i]-1).push_back(a[i]) ;
    }
}

void tree_d(int Sfrom , int Sto ,vector<int> &vf , vector<vector<int>> &vt , vector<vector<int>> &vc) {
    int n =vc.at(Sto-1).size() ;
    for (int i = 0 ; i<=n-1 ; i++) {
        if (vc.at(Sto-1).at(i)!=Sfrom) {
            vt.at(Sto-1).push_back(vc.at(Sto-1).at(i)) ;
            tree_d(Sto,vc.at(Sto-1).at(i),vf,vt,vc) ;
        }
        else {
            vf.at(Sto-1)=Sfrom ;
        }
    }
    return ;
}

int tree_m(int x , vector<vector<int>> &vt ,vector<int> &vm) {
    int n=0 ;
    for (int i = 0 ;i<vt.at(x-1).size() ; i++) {
        n+=tree_m(vt[x-1][i],vt,vm) ;
        n++ ;
    }
    vm[x-1]=n ;
    return n ;
}

void print_vector(vector<int> a) {
    int l = a.size()-1;
    for (int i= 0 ; i<= l ; i++) {
        cout << a[i] << " " ;
    }
    cout << "" << endl ;
    return ;
}

void print_matrix(vector<vector<int>> A) {
    int l ;
    l=A.size()-1 ;
    for (int i = 0 ; i<=l ;i++) {
        int la ;
        la=A.at(i).size()-1 ;
        for (int j = 0 ; j<= la ; j++) {
            cout << A[i][j] << " " ;
        }
        cout << "\n" ;
    }
    cout << "" << endl ;
    return ;
}

void ela(vector<vector<int>> &A , vector<int> P , int n) { //エラトステネスの篩
    vector<int> B(n+1) ;
    for (int i =1 ; i<= n ; i++) {
        B[i]=i ;
    }
    for (int i = 2 ; i<= n ; i++) {
        if (B[i]!=1) {
            int p = B[i] ;
            for (int j = 2*p ; j<= n ; j=j+p) {
                while (B[j]%p==0) {
                    B[j]=B[j]/p ;
                    A.at(j).push_back(p) ;
                }
            }
        }
    }
    return ;
}

void divisor(vector<vector<int>> &D , int n) {
    for (int i = 1 ; i<= n ; i++) {
        for (int j = i ; j<= n ; j=j+i) {
            D.at(j).push_back(i) ;
        }
    }
    return ;
}