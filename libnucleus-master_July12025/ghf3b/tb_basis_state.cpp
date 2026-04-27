#include "tb_basis_state.h"
#include <omp.h>

namespace ghf
{

void SingleP::build_T(std::string filename)
{
    std::ifstream file;
    file.open(filename.data());
    if (!file)
    {
        std::cout << "wrong at SP file path" << std::endl;
        exit(0);
    }

    // state.clear();

    char u1[256];   // unuse
    std::string u2; // unuse
    double u3;
    int n_max_t, l_max_t;
    int num;

    // cout << filename << endl;
    file.getline(u1, 256, '\n');
    file >> u2 >> u2 >> n_max_t >> u2 >> u2 >> l_max_t;
    file.getline(u1, 256, '\n');
    file >> num;
    file.getline(u1, 256, '\n');
    file.getline(u1, 256, '\n');

    // n_max = n_max_t;
    // l_max = l_max_t;
    State_SP state_t;
    // int index=0;
    // cout << "n_max_t = " << n_max << endl;
    // cout << "l_max_t = " << l_max << endl;
    // cout << "Read SP Num :" << num << endl;
    for (int i = 0; i < num; i++)
    {
        file >> state_t.tz_2 >> state_t.n >> state_t.l >> state_t.j_2 >> state_t.E >> state_t.index;
        // state_t.index=index;
        file.getline(u1, 256, '\n');
        // index++;
        this->state.push_back(state_t);
    }
    file.close();
    n_max_t = -1;
    l_max_t = -1;
    for (int i = 0; i < num; i++)
    {
        if (state[i].n > n_max_t)
            n_max_t = state[i].n;
        if (state[i].l > l_max_t)
            l_max_t = state[i].l;
    }
    n_max = n_max_t;
    l_max = l_max_t;
}

void SingleP::build_T(vector<vector<int>> sp_vec)
{
    cout << "   Start build_T(vector<vector<int>> sp_vec) " << endl;
    // state.clear();

    char u1[256];   // unuse
    std::string u2; // unuse
    double u3;
    int n_max_t, l_max_t;
    int num = sp_vec.size();

    // cout << filename << endl;
    // file.getline(u1, 256, '\n');
    // file >> u2 >> u2 >> n_max_t >> u2 >> u2 >> l_max_t;
    // file.getline(u1, 256, '\n');
    // file >> num;
    // file.getline(u1, 256, '\n');
    // file.getline(u1, 256, '\n');

    // n_max = n_max_t;
    // l_max = l_max_t;
    State_SP state_t;
    // int index=0;
    // cout << "n_max_t = " << n_max << endl;
    // cout << "l_max_t = " << l_max << endl;
    // cout << "Read SP Num :" << num << endl;
    for (int i = 0; i < num; i++)
    {

        state_t.tz_2 = sp_vec[i][0];
        state_t.n = sp_vec[i][1];
        state_t.l = sp_vec[i][2];
        state_t.j_2 = sp_vec[i][3];
        state_t.E = sp_vec[i][4];
        state_t.index = sp_vec[i][5];
        // index++;
        this->state.push_back(state_t);
    }
    // file.close();
    n_max_t = -1;
    l_max_t = -1;
    for (int i = 0; i < num; i++)
    {
        if (state[i].n > n_max_t)
            n_max_t = state[i].n;
        if (state[i].l > l_max_t)
            l_max_t = state[i].l;
    }
    this->n_max = n_max_t;
    this->l_max = l_max_t;
}

void SingleP::build_T_E(std::string filename)
{
    int Emax = -1;
    std::ifstream file;
    file.open(filename.data());
    if (!file)
    {
        std::cout << "wrong at SP file path E" << std::endl;
        exit(0);
    }
    char u1[256];   // unuse
    std::string u2; // unuse
    file >> Emax;
    file.getline(u1, 256, '\n');
    file.getline(u1, 256, '\n');

    int N_exch = 0;
    vector<int> index_A, index_B;
    if (!file.eof())
    {
        file >> N_exch;
        cout << "\t  -- N_exch = " << N_exch << endl;
        file.getline(u1, 256, '\n');
        index_A.resize(N_exch);
        index_B.resize(N_exch);
        for (int i = 0; i < N_exch; i++)
        {
            int a, b;
            file >> a >> b;
            index_A[i] = a;
            index_B[i] = b;
            file.getline(u1, 256, '\n');
            if (file.eof())
                break;
        }
    }
    file.close();
    cout << " SingleP::build_T_E E = " << Emax << endl;
    // n_max = n_max_t;
    // l_max = l_max_t;
    int n_max_t = -1;
    int l_max_t = -1;

    State_SP state_t;
    // int index=0;
    for (int E = 0; E <= Emax; E++)
    {
        for (int n = 0; n <= (Emax / 2 + 2); n++)
        {
            for (int l = 0; l <= Emax; l++)
            {
                if ((2 * n + l) != E)
                    continue;
                int j2_min = std::abs(2 * l - 1);
                int j2_max = std::abs(2 * l + 1);
                for (int j2 = j2_min; j2 <= j2_max; j2 = j2 + 2)
                {

                    state_t.n = n;
                    state_t.l = l;
                    state_t.j_2 = j2;
                    state_t.tz_2 = 0;
                    state_t.E = 2 * n + l;
                    // state_t.index=index;
                    // index++;
                    this->state.push_back(state_t);
                    if (n > n_max_t)
                        n_max_t = n;
                    if (l > l_max_t)
                        l_max_t = l;
                }
            }
        }
    }
    this->n_max = n_max_t;
    this->l_max = l_max_t;
    stable_sort(state.begin(), state.end(),
                [](State_SP a, State_SP b)
                {
                    // szhang
                    return (10000 * a.E - 100 * a.l - a.j_2 + 0.1 * a.tz_2) <=
                           (10000 * b.E - 100 * b.l - b.j_2 + 0.1 * b.tz_2);
                });
    int index = 0;
    for (int i = 0; i < state.size(); i++)
    {
        state[i].index = index;
        index++;
    }
    if (N_exch > 0)
    {
        for (int i = 0; i < N_exch; i++)
        {
            int A = index_A[i];
            int B = index_B[i];
            state[A].index = B;
            state[B].index = A;
            cout << "\t --- A:" << A << "\t B:" << B << endl;
        }
        stable_sort(state.begin(), state.end(), [](State_SP a, State_SP b) { return (a.index) <= (b.index); });
    }
}

void SingleP::build_T_E(int Emax)
{
    cout << " SingleP::build_T_E E = " << Emax << endl;
    // n_max = n_max_t;
    // l_max = l_max_t;
    int n_max_t = -1;
    int l_max_t = -1;

    State_SP state_t;
    // int index=0;
    for (int E = 0; E <= Emax; E++)
    {
        for (int n = 0; n <= (Emax / 2 + 2); n++)
        {
            for (int l = 0; l <= Emax; l++)
            {
                if ((2 * n + l) != E)
                    continue;
                int j2_min = std::abs(2 * l - 1);
                int j2_max = std::abs(2 * l + 1);
                for (int j2 = j2_min; j2 <= j2_max; j2 = j2 + 2)
                {

                    state_t.n = n;
                    state_t.l = l;
                    state_t.j_2 = j2;
                    state_t.tz_2 = 0;
                    state_t.E = 2 * n + l;
                    // state_t.index=index;
                    // index++;
                    this->state.push_back(state_t);
                    if (n > n_max_t)
                        n_max_t = n;
                    if (l > l_max_t)
                        l_max_t = l;
                }
            }
        }
    }
    this->n_max = n_max_t;
    this->l_max = l_max_t;
    stable_sort(state.begin(), state.end(),
                [](State_SP a, State_SP b)
                {
                    return (10000 * a.E - 100 * a.l - a.j_2 + 0.1 * a.tz_2) <=
                           (10000 * b.E - 100 * b.l - b.j_2 + 0.1 * b.tz_2);
                    // szhang
                    //    return (1000000 * a.E + 10000 * a.n + 100 * a.l - a.j_2 + 0.1 * a.tz_2) <=
                    //           (1000000 * b.E + 10000 * a.n + 100 * b.l - b.j_2 + 0.1 * b.tz_2);
                });
    int index = 0;
    for (int i = 0; i < state.size(); i++)
    {
        state[i].index = index;
        index++;
    }
}

void SingleP::build_Tz(std::string filename)
{
    std::ifstream file;
    file.open(filename.data());
    if (!file)
    {
        std::cout << "wrong at SP file path" << std::endl;
        exit(0);
    }

    // state.clear();

    char u1[256];   // unuse
    std::string u2; // unuse
    double u3;
    int n_max_t, l_max_t;
    int num;

    cout << filename << endl;
    file.getline(u1, 256, '\n');
    file >> u2 >> u2 >> n_max_t >> u2 >> u2 >> l_max_t;
    file.getline(u1, 256, '\n');
    file >> num;
    file.getline(u1, 256, '\n');
    file.getline(u1, 256, '\n');

    n_max = n_max_t;
    l_max = l_max_t;
    State_SP state_t;
    // int index=0;
    // cout << "n_max_t = " << n_max << endl;
    // cout << "l_max_t = " << l_max << endl;
    // cout << "Read SP Num :" << num << endl;
    this->state_Tz.clear();
    for (int i = 0; i < num; i++)
    {
        file >> state_t.tz_2 >> state_t.n >> state_t.l >> state_t.j_2 >> state_t.E >> state_t.index;
        // state_t.index=index;
        /*cout << state_t.tz_2 << "\t" << state_t.n << "\t" << state_t.l << "\t"
             << state_t.j_2 << "\t" << state_t.E << "\t" << state_t.index <<
           endl;/**/
        file.getline(u1, 256, '\n');
        // index++;
        this->state_Tz.push_back(state_t);
    }
    file.close();
}
void SingleP::build_Tz(int n_max_t, int l_max_t)
{
    n_max = n_max_t;
    l_max = l_max_t;
    State_SP state_t;
    // int index=0;
    for (int tz = -1; tz <= 1; tz = tz + 2)
    {
        for (int n = 0; n <= n_max; n++)
        {
            for (int l = 0; l <= l_max; l++)
            {
                int j2_min = std::abs(2 * l - 1);
                int j2_max = std::abs(2 * l + 1);
                for (int j2 = j2_min; j2 <= j2_max; j2 = j2 + 2)
                {
                    state_t.n = n;
                    state_t.l = l;
                    state_t.j_2 = j2;
                    state_t.tz_2 = tz;
                    state_t.E = 2 * n + l;
                    // state_t.index=index;
                    // index++;
                    this->state_Tz.push_back(state_t);
                }
            }
        }
    }
    stable_sort(state_Tz.begin(), state_Tz.end(),
                [](State_SP a, State_SP b) {
                    return (10000 * a.E - 100 * a.l - a.j_2 + 0.1 * a.tz_2) <=
                           (10000 * b.E - 100 * b.l - b.j_2 + 0.1 * b.tz_2);
                });
    int index = 0;
    for (int i = 0; i < state_Tz.size(); i++)
    {
        state_Tz[i].index = index;
        index++;
    }
}
void SingleP::build_Tz(int n_max_t, int l_max_t, int l_bad, int j2_bad)
{
    n_max = n_max_t;
    l_max = l_max_t;
    State_SP state_t;
    // int index=0;
    for (int tz = -1; tz <= 1; tz = tz + 2)
    {
        for (int n = 0; n <= n_max; n++)
        {
            for (int l = 0; l <= l_max; l++)
            {
                int j2_min = std::abs(2 * l - 1);
                int j2_max = std::abs(2 * l + 1);
                for (int j2 = j2_min; j2 <= j2_max; j2 = j2 + 2)
                {
                    if (l == l_bad && j2 == j2_bad)
                        continue;
                    state_t.n = n;
                    state_t.l = l;
                    state_t.j_2 = j2;
                    state_t.tz_2 = tz;
                    state_t.E = 2 * n + l;
                    // state_t.index=index;
                    // index++;
                    this->state_Tz.push_back(state_t);
                }
            }
        }
    }
    stable_sort(state_Tz.begin(), state_Tz.end(),
                [](State_SP a, State_SP b) {
                    return (10000 * a.E - 100 * a.l - a.j_2 + 0.1 * a.tz_2) <=
                           (10000 * b.E - 100 * b.l - b.j_2 + 0.1 * b.tz_2);
                });
    int index = 0;
    for (int i = 0; i < state_Tz.size(); i++)
    {
        state_Tz[i].index = index;
        index++;
    }
}
void SingleP::build_Tz()
{
    if (state.empty())
    {
        cout << "build_T first !" << endl;
        exit(0);
    }
    this->state_Tz.clear();
    for (int i = 0; i < state.size(); i++)
    {
        State_SP state_t;
        state_t.n = state[i].n;
        state_t.l = state[i].l;
        state_t.j_2 = state[i].j_2;
        state_t.E = state[i].E;
        state_t.tz_2 = -1;
        this->state_Tz.push_back(state_t);
        state_t.tz_2 = 1;
        this->state_Tz.push_back(state_t);
    }
    int index = 0;
    for (int i = 0; i < state_Tz.size(); i++)
    {
        state_Tz[i].index = index;
        index++;
    }
}

void SingleP::build_TzM(int n_max_t, int l_max_t, int l_bad, int j2_bad)
{
    n_max = n_max_t;
    l_max = l_max_t;
    State_SPM state_t;
    // int index=0;
    for (int tz = -1; tz <= 1; tz = tz + 2)
    {
        for (int n = 0; n <= n_max; n++)
        {
            for (int l = 0; l <= l_max; l++)
            {
                int j2_min = std::abs(2 * l - 1);
                int j2_max = std::abs(2 * l + 1);
                for (int j2 = j2_min; j2 <= j2_max; j2 = j2 + 2)
                {
                    if (l == l_bad && j2 == j2_bad)
                        continue;
                    for (int m_2 = -1 * j2; m_2 <= j2; m_2 = m_2 + 2)
                    {
                        state_t.n = n;
                        state_t.l = l;
                        state_t.j_2 = j2;
                        state_t.m_2 = m_2;
                        state_t.tz_2 = tz;
                        state_t.E = 2 * n + l;
                        // state_t.index=index;
                        // index++;
                        this->state_TzM.push_back(state_t);
                    }
                }
            }
        }
    }
    stable_sort(state_TzM.begin(), state_TzM.end(),
                [](State_SPM a, State_SPM b)
                {
                    return (100 * a.E + 10 * a.l - a.j_2 + 1000 * a.tz_2 + 0.01 * a.m_2) <=
                           (100 * b.E + 10 * b.l - b.j_2 + 1000 * b.tz_2 + 0.01 * b.m_2);
                });
    int index = 0;
    for (int i = 0; i < state_TzM.size(); i++)
    {
        state_TzM[i].index = index;
        index++;
    }
    int size = state_TzM.size();
    index_M2J.resize(size);
    for (int i = 0; i < size; i++)
    {
        int n = state_TzM[i].n;
        int l = state_TzM[i].l;
        int j_2 = state_TzM[i].j_2;
        int tz_2 = state_TzM[i].tz_2;
        int E = state_TzM[i].E;
        int index = -1;
        for (int j = 0; j < state_Tz.size(); j++)
        {
            if (state_Tz[j].n != n || state_Tz[j].l != l)
                continue;
            if (state_Tz[j].j_2 != j_2)
                continue;
            if (state_Tz[j].tz_2 != tz_2 || state_Tz[j].E != E)
                continue;
            index = j;
            break;
        }
        index_M2J[i] = index;
    }
}

void SingleP::build_T(int n_max_t, int l_max_t, int l_bad, int j2_bad)
{
    n_max = n_max_t;
    l_max = l_max_t;
    State_SP state_t;
    // int index=0;
    for (int tz = 0; tz <= 0; tz = tz + 2)
    {
        for (int n = 0; n <= n_max; n++)
        {
            for (int l = 0; l <= l_max; l++)
            {
                int j2_min = std::abs(2 * l - 1);
                int j2_max = std::abs(2 * l + 1);
                for (int j2 = j2_min; j2 <= j2_max; j2 = j2 + 2)
                {
                    if (l == l_bad && j2 == j2_bad)
                        continue;
                    state_t.n = n;
                    state_t.l = l;
                    state_t.j_2 = j2;
                    state_t.tz_2 = tz;
                    state_t.E = 2 * n + l;
                    // state_t.index=index;
                    // index++;
                    this->state.push_back(state_t);
                }
            }
        }
    }
    stable_sort(state.begin(), state.end(),
                [](State_SP a, State_SP b) {
                    return (10000 * a.E + 100 * a.l - a.j_2 + 0.1 * a.tz_2) <=
                           (10000 * b.E + 100 * b.l - b.j_2 + 0.1 * b.tz_2);
                });
    int index = 0;
    for (int i = 0; i < state.size(); i++)
    {
        state[i].index = index;
        index++;
    }
}

void SingleP::print()
{
    cout << "single particle state" << endl;
    cout << "n_max :" << n_max << "\t l_max" << l_max << endl;
    cout << "tz \t"
         << "n \t"
         << "l \t"
         << "j2 \t"
         << "E \t"
         << "index" << endl;
    for (int i = 0; i < state.size(); i++)
    {
        cout << state[i].tz_2 << "\t";
        cout << state[i].n << "\t";
        cout << state[i].l << "\t";
        cout << state[i].j_2 << "\t";
        cout << state[i].E << "\t";
        cout << state[i].index << "\t";
        cout << endl;
    }
}
void SingleP::print(int a_min, int a_max, int b_min, int b_max, int c_min, int c_max)
{
    cout << "single particle state" << endl;
    cout << "n_max :" << n_max << "\t l_max" << l_max << endl;
    cout << "tz \t"
         << "n \t"
         << "l \t"
         << "j2 \t"
         << "E \t"
         << "index \t"
         << "a \t"
         << "b \t"
         << "c \t" << endl;
    for (int i = 0; i < state.size(); i++)
    {
        cout << state[i].tz_2 << "\t";
        cout << state[i].n << "\t";
        cout << state[i].l << "\t";
        cout << state[i].j_2 << "\t";
        cout << state[i].E << "\t";
        cout << state[i].index << "\t";
        if (i >= a_min && i <= a_max)
        {
            cout << "*\t";
        }
        else
        {
            cout << " \t";
        }
        if (i >= b_min && i <= b_max)
        {
            cout << "*\t";
        }
        else
        {
            cout << " \t";
        }
        if (i >= c_min && i <= c_max)
        {
            cout << "*\t";
        }
        else
        {
            cout << " \t";
        }
        cout << endl;
    }
}
void SingleP::print(vector<vector<int>> TP_allow)
{
    cout << "single particle state" << endl;
    cout << "n_max :" << n_max << "\t l_max" << l_max << endl;
    cout << "tz \t"
         << "n \t"
         << "l \t"
         << "j2 \t"
         << "E \t"
         << "index \t"
         << "a' \t"
         << "b' \t"
         << "c' \t"
         << "a \t"
         << "b \t"
         << "c \t" << endl;
    for (int i = 0; i < state.size(); i++)
    {
        cout << state[i].tz_2 << "\t";
        cout << state[i].n << "\t";
        cout << state[i].l << "\t";
        cout << state[i].j_2 << "\t";
        cout << state[i].E << "\t";
        cout << state[i].index << "\t";
        if (i >= TP_allow[0][0] && i <= TP_allow[1][0])
        {
            cout << "*\t";
        }
        else
        {
            cout << " \t";
        }
        if (i >= TP_allow[0][1] && i <= TP_allow[1][1])
        {
            cout << "*\t";
        }
        else
        {
            cout << " \t";
        }
        if (i >= TP_allow[0][2] && i <= TP_allow[1][2])
        {
            cout << "*\t";
        }
        else
        {
            cout << " \t";
        }
        if (i >= TP_allow[0][3] && i <= TP_allow[1][3])
        {
            cout << "*\t";
        }
        else
        {
            cout << " \t";
        }
        if (i >= TP_allow[0][4] && i <= TP_allow[1][4])
        {
            cout << "*\t";
        }
        else
        {
            cout << " \t";
        }
        if (i >= TP_allow[0][5] && i <= TP_allow[1][5])
        {
            cout << "*\t";
        }
        else
        {
            cout << " \t";
        }
        cout << endl;
    }
}

void SingleP::print(vector<vector<int>> TP_allow, std::ofstream &f_file)
{
    f_file << "single particle state" << endl;
    f_file << "n_max :" << n_max << "\t l_max" << l_max << endl;
    f_file << "tz \t"
           << "n \t"
           << "l \t"
           << "j2 \t"
           << "E \t"
           << "index \t"
           << "a' \t"
           << "b' \t"
           << "c' \t"
           << "a \t"
           << "b \t"
           << "c \t" << endl;
    for (int i = 0; i < state.size(); i++)
    {
        f_file << state[i].tz_2 << "\t";
        f_file << state[i].n << "\t";
        f_file << state[i].l << "\t";
        f_file << state[i].j_2 << "\t";
        f_file << state[i].E << "\t";
        f_file << state[i].index << "\t";
        if (i >= TP_allow[0][0] && i <= TP_allow[1][0])
        {
            f_file << "*\t";
        }
        else
        {
            f_file << " \t";
        }
        if (i >= TP_allow[0][1] && i <= TP_allow[1][1])
        {
            f_file << "*\t";
        }
        else
        {
            f_file << " \t";
        }
        if (i >= TP_allow[0][2] && i <= TP_allow[1][2])
        {
            f_file << "*\t";
        }
        else
        {
            f_file << " \t";
        }
        if (i >= TP_allow[0][3] && i <= TP_allow[1][3])
        {
            f_file << "*\t";
        }
        else
        {
            f_file << " \t";
        }
        if (i >= TP_allow[0][4] && i <= TP_allow[1][4])
        {
            f_file << "*\t";
        }
        else
        {
            f_file << " \t";
        }
        if (i >= TP_allow[0][5] && i <= TP_allow[1][5])
        {
            f_file << "*\t";
        }
        else
        {
            f_file << " \t";
        }
        f_file << endl;
    }
}

void SingleP::print_DP(vector<vector<int>> TP_allow)
{
    cout << "single particle state" << endl;
    cout << "n_max :" << n_max << "\t l_max" << l_max << endl;
    cout << "tz \t"
         << "n \t"
         << "l \t"
         << "j2 \t"
         << "E \t"
         << "index \t"
         << "a' \t"
         << "b' \t"
         << "a \t"
         << "b \t" << endl;
    for (int i = 0; i < state.size(); i++)
    {
        cout << state[i].tz_2 << "\t";
        cout << state[i].n << "\t";
        cout << state[i].l << "\t";
        cout << state[i].j_2 << "\t";
        cout << state[i].E << "\t";
        cout << state[i].index << "\t";
        if (i >= TP_allow[0][0] && i <= TP_allow[1][0])
        {
            cout << "*\t";
        }
        else
        {
            cout << " \t";
        }
        if (i >= TP_allow[0][1] && i <= TP_allow[1][1])
        {
            cout << "*\t";
        }
        else
        {
            cout << " \t";
        }
        if (i >= TP_allow[0][2] && i <= TP_allow[1][2])
        {
            cout << "*\t";
        }
        else
        {
            cout << " \t";
        }
        if (i >= TP_allow[0][3] && i <= TP_allow[1][3])
        {
            cout << "*\t";
        }
        else
        {
            cout << " \t";
        }
        cout << endl;
    }
}

void SingleP::print_DP_Tz(vector<vector<int>> TP_allow)
{
    cout << "single particle state" << endl;
    cout << "n_max :" << n_max << "\t l_max" << l_max << endl;
    cout << "tz \t"
         << "n \t"
         << "l \t"
         << "j2 \t"
         << "E \t"
         << "index \t"
         << "a' \t"
         << "b' \t"
         << "a \t"
         << "b \t" << endl;
    for (int i = 0; i < state_Tz.size(); i++)
    {
        cout << state_Tz[i].tz_2 << "\t";
        cout << state_Tz[i].n << "\t";
        cout << state_Tz[i].l << "\t";
        cout << state_Tz[i].j_2 << "\t";
        cout << state_Tz[i].E << "\t";
        cout << state_Tz[i].index << "\t";
        if (i >= TP_allow[0][0] && i <= TP_allow[1][0])
        {
            cout << "*\t";
        }
        else
        {
            cout << " \t";
        }
        if (i >= TP_allow[0][1] && i <= TP_allow[1][1])
        {
            cout << "*\t";
        }
        else
        {
            cout << " \t";
        }
        if (i >= TP_allow[0][2] && i <= TP_allow[1][2])
        {
            cout << "*\t";
        }
        else
        {
            cout << " \t";
        }
        if (i >= TP_allow[0][3] && i <= TP_allow[1][3])
        {
            cout << "*\t";
        }
        else
        {
            cout << " \t";
        }

        cout << endl;
    }
}
void SingleP::print(std::string filename)
{
    std::ofstream file;
    file.open(filename);
    file << "single particle state" << endl;
    file << "n_max : " << n_max << "\t l_max : " << l_max << endl;
    file << state.size() << " single particle number" << endl;
    file << "tz \t"
         << "n \t"
         << "l \t"
         << "j2 \t"
         << "E \t"
         << "index" << endl;
    for (int i = 0; i < state.size(); i++)
    {
        file << state[i].tz_2 << "\t";
        file << state[i].n << "\t";
        file << state[i].l << "\t";
        file << state[i].j_2 << "\t";
        file << state[i].E << "\t";
        file << state[i].index << "\t";
        file << endl;
    }
    file.close();
}

void SingleP::print(std::ofstream &file)
{
    // std::ofstream file;
    // file.open(filename);
    file << "single particle state" << endl;
    file << "n_max : " << n_max << "\t l_max : " << l_max << endl;
    file << state.size() << " single particle number" << endl;
    file << "tz \t"
         << "n \t"
         << "l \t"
         << "j2 \t"
         << "E \t"
         << "index" << endl;
    for (int i = 0; i < state.size(); i++)
    {
        file << state[i].tz_2 << "\t";
        file << state[i].n << "\t";
        file << state[i].l << "\t";
        file << state[i].j_2 << "\t";
        file << state[i].E << "\t";
        file << state[i].index << "\t";
        file << endl;
    }
    // file.close();
}

void SingleP::print_Tz()
{
    cout << "single particle state" << endl;
    cout << "n_max :" << n_max << "\t l_max" << l_max << endl;
    cout << "tz \t"
         << "n \t"
         << "l \t"
         << "j2 \t"
         << "E \t"
         << "index" << endl;
    for (int i = 0; i < state_Tz.size(); i++)
    {
        cout << state_Tz[i].tz_2 << "\t";
        cout << state_Tz[i].n << "\t";
        cout << state_Tz[i].l << "\t";
        cout << state_Tz[i].j_2 << "\t";
        cout << state_Tz[i].E << "\t";
        cout << state_Tz[i].index << "\t";
        cout << endl;
    }
}
void SingleP::print_Tz(std::string filename)
{
    std::ofstream file;
    file.open(filename);
    file << "single particle state" << endl;
    file << "n_max :" << n_max << "\t l_max : " << l_max << endl;
    file << state_Tz.size() << " single particle number" << endl;
    file << "tz \t"
         << "n \t"
         << "l \t"
         << "j2 \t"
         << "E \t"
         << "index" << endl;
    for (int i = 0; i < state_Tz.size(); i++)
    {
        file << state_Tz[i].tz_2 << "\t";
        file << state_Tz[i].n << "\t";
        file << state_Tz[i].l << "\t";
        file << state_Tz[i].j_2 << "\t";
        file << state_Tz[i].E << "\t";
        file << state_Tz[i].index << "\t";
        file << endl;
    }
    file.close();
}

void SingleP::print_TzM(std::string filename)
{
    std::ofstream file;
    file.open(filename);
    file << "single particle state m-scheme" << endl;
    file << "n_max :" << n_max << "\t l_max : " << l_max << endl;
    file << state_TzM.size() << " single particle number" << endl;
    file << "tz \t"
         << "n \t"
         << "l \t"
         << "j2 \t"
         << "m2 \t"
         << "E \t"
         << "index" << endl;
    for (int i = 0; i < state_TzM.size(); i++)
    {
        file << state_TzM[i].tz_2 << "\t";
        file << state_TzM[i].n << "\t";
        file << state_TzM[i].l << "\t";
        file << state_TzM[i].j_2 << "\t";
        file << state_TzM[i].m_2 << "\t";
        file << state_TzM[i].E << "\t";
        file << state_TzM[i].index << "\t";
        file << endl;
    }
    file.close();
}

int SingleP::FindSP(int n, int l, int j2, int tz_2)
{
    int size = state.size();
    int index = -1;
    for (int i = 0; i < size; i++)
    {
        if (tz_2 == state[i].tz_2 && j2 == state[i].j_2)
        {
            if (n == state[i].n && l == state[i].l)
            {
                index = i;
                break;
            }
        }
    }
    return index;
}
int SingleP::FindSP_Tz(int n, int l, int j2, int tz_2)
{
    int size_Tz = state_Tz.size();
    int index = -1;
    for (int i = 0; i < size_Tz; i++)
    {
        if (tz_2 == state_Tz[i].tz_2 && j2 == state_Tz[i].j_2)
        {
            if (n == state_Tz[i].n && l == state_Tz[i].l)
            {
                index = i;
                break;
            }
        }
    }
    return index;
}

//~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~end Single
// Particle~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~//
int DoubleP::Tri(int &j2a, int &j2b, int &j2c)
{
    // I+J>=K, I+K>=J, J+K>=I,
    // I/2+J/2+K/2 = INTEGER.
    // TRI=1, WHEN TRIADIC CONDITION IS FULFILLED, TRI=-1 OTHERWISE
    int L2 = j2a + j2b + j2c;
    if (int(L2) != (L2 / 2) * 2)
        return -1;
    L2 = L2 / 2;
    if (j2a * j2b * j2c < 0)
        return -1;
    if ((L2 - j2a) * (L2 - j2b) * (L2 - j2c) < 0)
        return -1;
    return 1;
}

void DoubleP::build_Constrain(SingleP &sp_t)
{
    vector<int> abc_vec(4);
    int DP_allow_file_num;
    char u1[256]; // unuse
    std::ifstream DPinput_file;
    DPinput_file.open("data/Input/DP.Input");

    for (int i = 0; i < 4; i++)
    {

        int A = -1;
        DPinput_file >> A;
        // cout << A << "\t** " << endl;
        abc_vec[i] = A;
        DPinput_file.getline(u1, 256, '\n');
    }
    DPinput_file >> DP_allow_file_num;
    DPinput_file.close();

    int a_min = abc_vec[0];
    int a_max = abc_vec[1];
    int b_min = abc_vec[2];
    int b_max = abc_vec[3];

    vector<vector<vector<int>>> DP_allow_gather_Tz;
    vector<int> E_cut_gather;
    vector<int> Same_Particles_gather;
    vector<vector<int>> E_sign_gather;

    //
    // int TP_allow_file_num = 2;

    std::ifstream DP_Allow_file;
    for (int i = 0; i < DP_allow_file_num; i++)
    {
        vector<vector<int>> DP_allow_vec;
        vector<vector<int>> DP_allow_vec_Tz;

        DP_allow_vec.resize(2);
        DP_allow_vec_Tz.resize(2);
        for (int j = 0; j < 2; j++)
        {
            DP_allow_vec[j].resize(4);
            DP_allow_vec_Tz[j].resize(4);
        }
        vector<int> E_sign(4);
        int Same_Particles_Flag;
        int E_cut;
        int ii = i;
        std::string filename = "data/Input/DP_allow_" + std::to_string(ii);
        filename += ".Input";
        DP_Allow_file.open(filename);
        DP_Allow_file >> E_cut;
        DP_Allow_file.getline(u1, 256, '\n');
        DP_Allow_file >> Same_Particles_Flag;
        DP_Allow_file.getline(u1, 256, '\n');
        for (int i = 0; i < 4; i++)
        {
            int min, max;
            DP_Allow_file >> min >> max >> E_sign[i];
            // cout << "\t TP allow : " << min << "\t" << max << endl;
            // cout << A << "\t** " << endl;
            DP_allow_vec[0][i] = min;
            DP_allow_vec[1][i] = max;
            DP_allow_vec_Tz[0][i] = min * 2;
            DP_allow_vec_Tz[1][i] = max * 2 + 1;
            DP_Allow_file.getline(u1, 256, '\n');
        }
        DP_Allow_file.close();
        DP_allow_gather_Tz.push_back(DP_allow_vec_Tz);
        E_cut_gather.push_back(E_cut);
        E_sign_gather.push_back(E_sign);
        Same_Particles_gather.push_back(Same_Particles_Flag);

        sp_t.print_DP(DP_allow_vec);
    }
    // cout<<"a_max : "<<a_max<<"\t b_max : "<<b_max<<endl;
    this->build_Tz(sp_t, 2 * a_min, 2 * a_max + 1, 2 * b_min, 2 * b_max + 1);
    // this->print_Tz("data/DP_Tz_un1.dat");
    // this->print_channel_Tz("data/DP_channel_Tz_un1.dat");
    this->Select_FI_Tz(sp_t, DP_allow_gather_Tz);
    // this->print_Tz("data/DP_Tz_un2.dat");
    // this->print_channel_Tz("data/DP_channel_Tz_un2.dat");
    this->Delet_Sort_Tz();

    this->print_Tz("data/DP_Tz.dat");
    this->print_channel_Tz("data/DP_channel_Tz.dat");
}

void DoubleP::build_Constrain_Luigi(SingleP &sp_t, int E_model_SP)
{
    vector<int> abc_vec(4);
    int DP_allow_file_num;
    char u1[256]; // unuse
    std::ifstream DPinput_file;
    // DPinput_file.open(file_DP);
    DPinput_file.open("data/Input/DP.Input");

    for (int i = 0; i < 4; i++)
    {

        int A = -1;
        DPinput_file >> A;
        // cout << A << "\t** " << endl;
        abc_vec[i] = A;
        DPinput_file.getline(u1, 256, '\n');
    }
    DPinput_file >> DP_allow_file_num;
    DPinput_file.getline(u1, 256, '\n');
    int E_cut;
    DPinput_file >> E_cut;
    DPinput_file.close();

    int a_min = abc_vec[0];
    int a_max = abc_vec[1];
    int b_min = abc_vec[2];
    int b_max = abc_vec[3];
    cout << "Ecut = " << E_cut << "\t E_model_SP = " << E_model_SP << endl;
    this->E_cut_Luigi = E_cut;
    this->E_model_SP_Luigi = E_model_SP;
    // cout<<"a_max : "<<a_max<<"\t b_max : "<<b_max<<endl;
    this->build_Tz(sp_t, 2 * a_min, 2 * a_max + 1, 2 * b_min, 2 * b_max + 1);
    // this->print_Tz("data/DP_Tz_un1.dat");
    // this->print_channel_Tz("data/DP_channel_Tz_un1.dat");
    // this->Select_FI_Tz(sp_t, DP_allow_gather_Tz);
    this->Select_FI_Tz_Luigi(sp_t, E_cut, E_model_SP);
    // this->print_Tz("data/DP_Tz_un2.dat");
    // this->print_channel_Tz("data/DP_channel_Tz_un2.dat");
    this->print_Tz("data/DP_Tz_unsort.dat");
    this->Delet_Sort_Tz();

    this->print_Tz("data/DP_Tz.dat");
    this->print_channel_Tz("data/DP_channel_Tz.dat");
    // Find j2max_sp
    int j2max_sp_t = 1;
    int sp_min = a_min;
    int sp_max = 2 * a_max + 1;

    for (int i = sp_min; i <= sp_max; i++)
    {
        int j2 = sp_t.state_Tz[i].j_2;
        if (j2 > j2max_sp_t)
            j2max_sp_t = j2;
    }
    this->j2max_sp = j2max_sp_t;
}

void DoubleP::build_Tz(SingleP &sp_t, int a_beg, int a_end, int b_beg, int b_end)
{
    int j2a_max_a = -1;
    int j2a_max_b = -1;

    int size_sp = sp_t.state_Tz.size();
    if (a_end > size_sp || b_end > size_sp)
    {
        cout << "Wrong @ DoubleP::build_Tz " << endl;
        exit(0);
    }

    for (int a = a_beg; a <= a_end; a++)
    {
        int j2_t = sp_t.state_Tz[a].j_2;
        if (j2_t > j2a_max_a)
            j2a_max_a = j2_t;
    }
    for (int b = b_beg; b <= b_end; b++)
    {
        int j2_t = sp_t.state_Tz[b].j_2;
        if (j2_t > j2a_max_b)
            j2a_max_b = j2_t;
    }

    J2_max = j2a_max_a + j2a_max_b;
    int chan_size = (J2_max) / 2 + 1;
    chan_size = chan_size * 3; // Tz = -1,0,1
    state_Tz.clear();
    state_Tz.resize(chan_size);
    cout << "DP size_channel : " << chan_size << endl;
    State_DP state_t;
    int tot_num = 0;
    int chan_num = -1;
    for (int T2z = -2; T2z <= 2; T2z = T2z + 2)
    {
        for (int J_2 = 0; J_2 <= J2_max; J_2 = J_2 + 2)
        {
            chan_num++;
            for (int a = a_beg; a <= a_end; a++)
            {
                for (int b = b_beg; b <= b_end; b++)
                {
                    if (T2z != (sp_t.state_Tz[a].tz_2 + sp_t.state_Tz[b].tz_2))
                        continue;
                    if (Tri(J_2, sp_t.state_Tz[a].j_2, sp_t.state_Tz[b].j_2) != 1)
                        continue;
                    state_t.I = -1;
                    state_t.F = -1;
                    state_t.a = a;
                    state_t.b = b;
                    state_t.J_2 = J_2;
                    state_t.T_2z = T2z;
                    state_t.E = sp_t.state_Tz[a].E + sp_t.state_Tz[b].E;
                    this->state_Tz[chan_num].push_back(state_t);
                    tot_num++;
                }
            }
        }
    }
    cout << "DP total Num : " << tot_num << endl;
    this->sort_Tz();
}

void DoubleP::build_Tz_Half(SingleP &sp_t, int a_beg, int a_end, int b_beg, int b_end)
{
    int j2a_max_a = -1;
    int j2a_max_b = -1;

    int size_sp = sp_t.state_Tz.size();
    if (a_end > size_sp || b_end > size_sp)
    {
        cout << "Wrong @ DoubleP::build_Tz " << endl;
        exit(0);
    }

    for (int a = a_beg; a <= a_end; a++)
    {
        int j2_t = sp_t.state_Tz[a].j_2;
        if (j2_t > j2a_max_a)
            j2a_max_a = j2_t;
    }
    for (int b = b_beg; b <= b_end; b++)
    {
        int j2_t = sp_t.state_Tz[b].j_2;
        if (j2_t > j2a_max_b)
            j2a_max_b = j2_t;
    }

    J2_max = j2a_max_a + j2a_max_b;
    int chan_size = (J2_max) / 2 + 1;
    chan_size = chan_size * 3; // Tz = -1,0,1
    state_Tz.clear();
    state_Tz.resize(chan_size);
    cout << "DP size_channel : " << chan_size << endl;
    State_DP state_t;
    int tot_num = 0;
    int chan_num = -1;
    for (int T2z = -2; T2z <= 2; T2z = T2z + 2)
    {
        for (int J_2 = 0; J_2 <= J2_max; J_2 = J_2 + 2)
        {
            chan_num++;
            for (int a = a_beg; a <= a_end; a++)
            {
                // int tz_a = sp_t.state_Tz[a].tz_2;
                for (int b = b_beg; b <= b_end; b++)
                {
                    // int tz_b = sp_t.state_Tz[b].tz_2;
                    if (T2z != (sp_t.state_Tz[a].tz_2 + sp_t.state_Tz[b].tz_2))
                        continue;
                    if (Tri(J_2, sp_t.state_Tz[a].j_2, sp_t.state_Tz[b].j_2) != 1)
                        continue;
                    // Antisymmetry condition (1+(-1)^{Jab}\delta_{ab}) != 0
                    // int ph_Jab = J_2 / 2;
                    // if (a == b && (ph_Jab % 2 == 1))
                    //   continue;
                    // if (sp_t.state_Tz[a].l == 0 && sp_t.state_Tz[b].l == 0 && a == b)
                    //   continue;
                    // if ((tz_a == tz_b) && a > b)
                    //   continue;
                    // if ((tz_a != tz_b) && (tz_a < tz_b))
                    //   continue;
                    state_t.I = -1;
                    state_t.F = -1;
                    state_t.a = a;
                    state_t.b = b;
                    state_t.J_2 = J_2;
                    state_t.T_2z = T2z;
                    state_t.Par = (sp_t.state_Tz[a].l + sp_t.state_Tz[b].l) % 2;
                    state_t.E = sp_t.state_Tz[a].E + sp_t.state_Tz[b].E;
                    this->state_Tz[chan_num].push_back(state_t);
                    tot_num++;
                }
            }
        }
    }
    cout << "DP total Num : " << tot_num << endl;
    this->sort_Tz();
}

void DoubleP::sort_Tz()
{

    // Sort state
    auto it = state_Tz.begin();
    while (it != state_Tz.end())
    {
        if (it->empty())
        {
            it = state_Tz.erase(it);
        }
        else
        {
            it++;
        }
    }
    int chan_size = state_Tz.size();
    for (int i = 0; i < chan_size; i++)
    {
        stable_sort(state_Tz[i].begin(), state_Tz[i].end(),
                    [](State_DP a, State_DP b)
                    {
                        return (1000000 * a.E + 100000 * a.T_2z + 10000 * a.J_2 + 100 * a.a + a.b) <
                               (1000000 * b.E + 100000 * b.T_2z + 10000 * b.J_2 + 100 * b.a + b.b);
                    });
        int index = 0;
        for (int j = 0; j < state_Tz[i].size(); j++)
        {
            state_Tz[i][j].index = index;
            index++;
        }
    }

    // cout<<"good? 1 "<<endl;
    // Rebuild Channel
    chan_size = state_Tz.size();
    channel_Tz.clear();

    int all_size_T_t = 0;
    for (int i = 0; i < chan_size; i++)
    {
        all_size_T_t += state_Tz[i].size();
    }
    this->all_size_Tz = all_size_T_t;

    channel_Tz.resize(chan_size);

    for (int i = 0; i < chan_size; i++)
    {
        if (state_Tz[i].empty())
        {
            channel_Tz[i].num = 0;
            channel_Tz[i].J_2 = 0;
            channel_Tz[i].T_2 = 0;
            channel_Tz[i].E_min = 0;
            channel_Tz[i].E_max = 0;
            // channel.erase(i);
        }
        else
        {
            channel_Tz[i].num = state_Tz[i].size();
            channel_Tz[i].J_2 = state_Tz[i][0].J_2;
            channel_Tz[i].T_2z = state_Tz[i][0].T_2z;
            int E_min = state_Tz[i][0].E;
            int E_max = state_Tz[i][0].E;
            for (int j = 0; j < state_Tz[i].size(); j++)
            {
                if (E_min > state_Tz[i][j].E)
                    E_min = state_Tz[i][j].E;
                if (E_max < state_Tz[i][j].E)
                    E_max = state_Tz[i][j].E;
            }
            channel_Tz[i].E_min = E_min;
            channel_Tz[i].E_max = E_max;
        }
    }
    // cout<<"good? 2 "<<endl;

    // mark the indexE
    for (int i = 0; i < chan_size; i++)
    {
        int Emin = channel_Tz[i].E_min;
        int Emax = channel_Tz[i].E_max;
        channel_Tz[i].indexE.resize(Emax + 1);
        channel_Tz[i].indexE_beg.resize(Emax + 1);
        int flag = 1;
        for (int j = 0; j < state_Tz[i].size(); j++)
        {
            channel_Tz[i].indexE[state_Tz[i][j].E] = state_Tz[i][j].index;
        }
        for (int E = Emin; E <= Emax; E++)
        {
            int indexE_beg = 0;
            for (int j = 0; j < state_Tz[i].size(); j++)
            {
                if (state_Tz[i][j].E == E)
                {
                    indexE_beg = j;
                    break;
                }
            }
            channel_Tz[i].indexE_beg[E] = indexE_beg;
        }
    }
    // mark channel_TP.E_min/max_F/I
    for (int ch = 0; ch < chan_size; ch++)
    {
        int Emin_f_t = 100;
        int Emin_i_t = 100;
        int Emax_f_t = 0;
        int Emax_i_t = 0;
        int Emax_t = 0;
        int Emin_t = 100;

        for (int i = 0; i < state_Tz[ch].size(); i++)
        {
            int E_t = state_Tz[ch][i].E;
            if (Emin_t > E_t)
                Emin_t = E_t;
            if (Emax_t < E_t)
                Emax_t = E_t;
            if (state_Tz[ch][i].F > 0)
            {
                Emin_f_t = Emin_t;
                Emax_f_t = Emax_t;
            }
            if (state_Tz[ch][i].I > 0)
            {
                Emin_i_t = Emin_t;
                Emax_i_t = Emax_t;
            }
        }

        this->channel_Tz[ch].E_min_F = Emin_f_t;
        this->channel_Tz[ch].E_min_I = Emin_i_t;
        this->channel_Tz[ch].E_max_F = Emax_f_t;
        this->channel_Tz[ch].E_max_I = Emax_i_t;
    }
    // cout<<"good? 3 "<<endl;

    // Find J2_max
    int J2_max_t = 1;
    for (int i = 0; i < chan_size; i++)
    {
        if (channel_Tz[i].J_2 > J2_max_t)
            J2_max_t = channel_Tz[i].J_2;
    }
    // cout<<"good? 4 "<<endl;

    this->J2_max_DP = J2_max_t;

    // cout<<"good? 5 "<<endl;
    // cout<<"good? 6 "<<endl;
}
void DoubleP::sort()
{

    // Sort state
    auto it = state.begin();
    while (it != state.end())
    {
        if (it->empty())
        {
            it = state.erase(it);
        }
        else
        {
            it++;
        }
    }
    int chan_size = state.size();
    for (int i = 0; i < chan_size; i++)
    {
        stable_sort(state[i].begin(), state[i].end(),
                    [](State_DP a, State_DP b)
                    {
                        return (1000000 * a.E + 100000 * a.T_2 + 10000 * a.J_2 + 1000 * a.Par + 100 * a.a + a.b) <
                               (1000000 * b.E + 100000 * b.T_2 + 10000 * b.J_2 + 1000 * b.Par + 100 * b.a + b.b);
                    });
        int index = 0;
        for (int j = 0; j < state[i].size(); j++)
        {
            state[i][j].index = index;
            index++;
        }
    }

    // cout<<"good? 1 "<<endl;
    // Rebuild Channel
    chan_size = state.size();
    channel.clear();

    int all_size_T_t = 0;
    for (int i = 0; i < chan_size; i++)
    {
        all_size_T_t += state[i].size();
    }
    this->all_size_T = all_size_T_t;

    channel.resize(chan_size);

    for (int i = 0; i < chan_size; i++)
    {
        if (state[i].empty())
        {
            channel[i].num = 0;
            channel[i].J_2 = 0;
            channel[i].T_2 = 0;
            channel[i].E_min = 0;
            channel[i].E_max = 0;
            // channel.erase(i);
        }
        else
        {
            channel[i].num = state[i].size();
            channel[i].J_2 = state[i][0].J_2;
            channel[i].T_2 = state[i][0].T_2;
            int E_min = state[i][0].E;
            int E_max = state[i][0].E;
            for (int j = 0; j < state[i].size(); j++)
            {
                if (E_min > state[i][j].E)
                    E_min = state[i][j].E;
                if (E_max < state[i][j].E)
                    E_max = state[i][j].E;
            }
            channel[i].E_min = E_min;
            channel[i].E_max = E_max;
        }
    }
    // cout<<"good? 2 "<<endl;

    // mark the indexE
    for (int i = 0; i < chan_size; i++)
    {
        int Emin = channel[i].E_min;
        int Emax = channel[i].E_max;
        channel[i].indexE.resize(Emax + 1);
        channel[i].indexE_beg.resize(Emax + 1);
        int flag = 1;
        for (int j = 0; j < state[i].size(); j++)
        {
            channel[i].indexE[state[i][j].E] = state[i][j].index;
        }
        for (int E = Emin; E <= Emax; E++)
        {
            int indexE_beg = 0;
            for (int j = 0; j < state[i].size(); j++)
            {
                if (state[i][j].E == E)
                {
                    indexE_beg = j;
                    break;
                }
            }
            channel[i].indexE_beg[E] = indexE_beg;
        }
    }
    // mark channel_TP.E_min/max_F/I
    for (int ch = 0; ch < chan_size; ch++)
    {
        int Emin_f_t = 100;
        int Emin_i_t = 100;
        int Emax_f_t = 0;
        int Emax_i_t = 0;
        int Emax_t = 0;
        int Emin_t = 100;

        for (int i = 0; i < state[ch].size(); i++)
        {
            int E_t = state[ch][i].E;
            if (Emin_t > E_t)
                Emin_t = E_t;
            if (Emax_t < E_t)
                Emax_t = E_t;
            if (state[ch][i].F > 0)
            {
                Emin_f_t = Emin_t;
                Emax_f_t = Emax_t;
            }
            if (state[ch][i].I > 0)
            {
                Emin_i_t = Emin_t;
                Emax_i_t = Emax_t;
            }
        }

        this->channel[ch].E_min_F = Emin_f_t;
        this->channel[ch].E_min_I = Emin_i_t;
        this->channel[ch].E_max_F = Emax_f_t;
        this->channel[ch].E_max_I = Emax_i_t;
    }
    // cout<<"good? 3 "<<endl;

    // Find J2_max
    int J2_max_t = 1;
    for (int i = 0; i < chan_size; i++)
    {
        if (channel[i].J_2 > J2_max_t)
            J2_max_t = channel[i].J_2;
    }
    // cout<<"good? 4 "<<endl;

    this->J2_max_DP = J2_max_t;

    // cout<<"good? 5 "<<endl;
    // cout<<"good? 6 "<<endl;
}
int DoubleP::FindC_Tz(int J2, int T_2z)
{
    // Find Channel with J2 T2
    int res = -1;
    int size = channel_Tz.size();
    if (size == 0)
        return -1;
    for (int i = 0; i < size; i++)
    {
        if (J2 == channel_Tz[i].J_2 && T_2z == channel_Tz[i].T_2z)
        {
            res = i;
            break;
        }
    }
    if (res == -1)
    {
        cout << "wrong at find channel in DoubleP::FindC_Tz " << endl;
        cout << "\t J2 = " << J2 << "\t T_2z = " << T_2z << endl;
        exit(0);
    }
    return res;
}

int DoubleP::FindDP_Tz(int J2, int T_2z, int a, int b)
{
    int index = -1;
    int ch_Tz = FindC_Tz(J2, T_2z);
    int size = state_Tz[ch_Tz].size();
    for (int i = 0; i < size; i++)
    {
        int a_t = state_Tz[ch_Tz][i].a;
        int b_t = state_Tz[ch_Tz][i].b;

        if (b_t != b || a_t != a)
            continue;
        index = i;
        break;
    }
    if (index == -1)
    {
        cout << "wrong at find DP in DoubleP::FindDP_Tz " << endl;
        cout << "J2 = " << J2 << "\t T_2z = " << T_2z << "\t ch_Tz = " << ch_Tz << "\t a = " << a << "\t b = " << b
             << endl;
        exit(0);
    }
    return index;
}

int DoubleP::FindDP_Tz(int &ch_Tz, int &a, int &b)
{
    int index = -1;
    if (ch_Tz < 0)
    {
        cout << "Wrong @ DoubleP::FindDP_Tz   ch_Tz < 0" << endl;
    }
    // int ch_Tz = FindC_Tz(J2, T_2z);
    int size = state_Tz[ch_Tz].size();
    for (int i = 0; i < size; i++)
    {
        int a_t = state_Tz[ch_Tz][i].a;
        int b_t = state_Tz[ch_Tz][i].b;

        if (b_t != b || a_t != a)
            continue;
        index = i;
        break;
    }
    if (index == -1)
    {
        cout << "wrong at find DP in DoubleP::FindDP_Tz " << endl;
        cout << "\t ch_Tz = " << ch_Tz << "\t a = " << a << "\t b = " << b << endl;
        exit(0);
    }
    return index;
}

int DoubleP::FindDP(int &ch, int &a, int &b)
{
    int index = -1;
    if (ch < 0)
    {
        cout << "Wrong @ DoubleP::FindDP   ch < 0" << endl;
    }
    // int ch_Tz = FindC_Tz(J2, T_2z);
    int size = state[ch].size();
    for (int i = 0; i < size; i++)
    {
        int a_t = state[ch][i].a;
        int b_t = state[ch][i].b;

        if (b_t != b || a_t != a)
            continue;
        index = i;
        break;
    }
    if (index == -1)
    {
        cout << "wrong at find DP in DoubleP::FindDP " << endl;
        cout << "\t ch = " << ch << "\t a = " << a << "\t b = " << b << endl;
        exit(0);
    }
    return index;
}
int DoubleP::FindC(int J2, int T_2)
{
    // Find Channel with J2 T2
    int res = -1;
    int size = channel.size();
    if (size == 0)
        return -1;
    for (int i = 0; i < size; i++)
    {
        if (J2 == channel[i].J_2 && T_2 == channel[i].T_2)
        {
            res = i;
            break;
        }
    }
    if (res == -1)
    {
        cout << "wrong at find channel in DoubleP::FindC " << endl;
        cout << "\t J2 = " << J2 << "\t T_2 = " << T_2 << endl;
        exit(0);
    }
    return res;
}

void DoubleP::print(std::string filename)
{
    std::ofstream file;
    file.open(filename);
    file << "a b JJ-coupling state" << endl;
    file << "Energy tot Max is : " << Emax << " ( hbar-omega )" << endl;
    file << "total number of basis is : " << endl;

    file << all_size_T << endl;
    file << channel.size() << "\t channel number" << endl;
    for (int i = 0; i < channel.size(); i++)
    {
        file << state[i].size() << "\t";
    }
    file << endl;
    for (int i = 0; i < channel.size(); i++)
    {
        file << "===== J channel : =====" << i << endl;
        file << "J2 \t"
             << "T_2 \t"
             << "a \t"
             << "b \t"
             << "E \t"
             << "index \t F\t I" << endl;
        for (int j = 0; j < state[i].size(); j++)
        {
            file << state[i][j].J_2 << "\t";
            file << state[i][j].T_2 << "\t";
            file << state[i][j].a << "\t";
            file << state[i][j].b << "\t";
            file << state[i][j].E << "\t";
            file << state[i][j].index << "\t";
            file << state[i][j].F << "\t";
            file << state[i][j].I << "\t";
            /*if (state_Tz[i][j].F > 0)
              file << "*";
            file << "\t";
            if (state_Tz[i][j].I > 0)
              file << "* \t";/**/

            file << endl;
        }
    }
    file.close();
}

void DoubleP::print_Tz(std::string filename)
{
    std::ofstream file;
    file.open(filename);
    file << "a b JJ-coupling state_Tz" << endl;
    file << "Energy tot Max is : " << Emax << " ( hbar-omega )" << endl;
    file << "total number of basis is : " << endl;

    file << all_size_Tz << endl;
    file << channel_Tz.size() << "\t channel_Tz number" << endl;
    for (int i = 0; i < channel_Tz.size(); i++)
    {
        file << state_Tz[i].size() << "\t";
    }
    file << endl;
    for (int i = 0; i < channel_Tz.size(); i++)
    {
        file << "===== J channel_Tz : =====" << i << endl;
        file << "J2 \t"
             << "T_2z \t"
             << "a \t"
             << "b \t"
             << "E \t"
             << "index \t F\t I" << endl;
        for (int j = 0; j < state_Tz[i].size(); j++)
        {
            file << state_Tz[i][j].J_2 << "\t";
            file << state_Tz[i][j].T_2z << "\t";
            file << state_Tz[i][j].a << "\t";
            file << state_Tz[i][j].b << "\t";
            file << state_Tz[i][j].E << "\t";
            file << state_Tz[i][j].index << "\t";
            file << state_Tz[i][j].F << "\t";
            file << state_Tz[i][j].I << "\t";
            /*if (state_Tz[i][j].F > 0)
              file << "*";
            file << "\t";
            if (state_Tz[i][j].I > 0)
              file << "* \t";/**/

            file << endl;
        }
    }
    file.close();
}

void DoubleP::print_channel(std::string filename)
{
    std::ofstream file;
    file.open(filename);
    int size = this->channel.size();
    file << " DP channel Total Num: " << size << endl;
    file << "index \t"
         << "num \t"
         << "J2 \t"
         << "T_2 \t"
         << "E_min \t"
         << "E_max \t" << endl;
    for (int i = 0; i < size; i++)
    {
        file << i << "\t" << channel[i].num << "\t" << channel[i].J_2 << "\t" << channel[i].T_2 << "\t"
             << channel[i].E_min << "\t" << channel[i].E_max << endl;
    }
    file << "E_min and E_max index:" << endl;
    file << "\t \t   "
         << "E : 0\t1\t2 \t3 \t4 \t5 ....." << endl;
    for (int i = 0; i < size; i++)
    {
        file << "channel : " << i << endl;
        file << "\t E_min index : ";
        for (int j = 0; j < channel[i].indexE_beg.size(); j++)
        {
            file << channel[i].indexE_beg[j] << "\t";
        }
        file << endl;
        file << "\t E_max index : ";
        for (int j = 0; j < channel[i].indexE.size(); j++)
        {
            file << channel[i].indexE[j] << "\t";
        }
        file << endl;
    }
    file.close();
}

void DoubleP::print_channel_Tz(std::string filename)
{
    std::ofstream file;
    file.open(filename);
    int size = this->channel_Tz.size();
    file << " DP channel_Tz Total Num: " << size << endl;
    file << "index \t"
         << "num \t"
         << "J2 \t"
         << "T_2z \t"
         << "E_min \t"
         << "E_max \t" << endl;
    for (int i = 0; i < size; i++)
    {
        file << i << "\t" << channel_Tz[i].num << "\t" << channel_Tz[i].J_2 << "\t" << channel_Tz[i].T_2z << "\t"
             << channel_Tz[i].E_min << "\t" << channel_Tz[i].E_max << endl;
    }
    file << "E_min and E_max index:" << endl;
    file << "\t \t   "
         << "E : 0\t1\t2 \t3 \t4 \t5 ....." << endl;
    for (int i = 0; i < size; i++)
    {
        file << "channel : " << i << endl;
        file << "\t E_min index : ";
        for (int j = 0; j < channel_Tz[i].indexE_beg.size(); j++)
        {
            file << channel_Tz[i].indexE_beg[j] << "\t";
        }
        file << endl;
        file << "\t E_max index : ";
        for (int j = 0; j < channel_Tz[i].indexE.size(); j++)
        {
            file << channel_Tz[i].indexE[j] << "\t";
        }
        file << endl;
    }
    file.close();
}

void DoubleP::Select_FI_Tz(SingleP &sp_t, vector<vector<vector<int>>> allow_FI_gather)
{
    // orbits which particles can run :
    //  min: allow_FI[0][a', b', c', a, b, c]
    //  max: allow_FI[1][a', b', c', a, b, c]
    int file_num = allow_FI_gather.size();
    int sp_min_t = 100;
    int sp_max_t = -1;

    int Flag = 0;
    for (int k = 0; k < file_num; k++)
    {
        Flag = std::pow(10, k);

        vector<vector<int>> allow_FI;
        allow_FI = allow_FI_gather[k];
        // cout << "\ta'\t b'\t c'\t a\t b\t c\t" << endl;
        /*for (int i = 0; i < 2; i++) {
          if (i == 0)
            cout << "min: \t";
          if (i == 1)
            cout << "max: \t";
          for (int j = 0; j < 4; j++) {
            cout << allow_FI[i][j] << "\t";
            if (allow_FI[i][j] > sp_max_t)
              sp_max_t = allow_FI[i][j];
            if (allow_FI[i][j] < sp_min_t)
              sp_min_t = allow_FI[i][j];
          }
          cout << endl;
        }/**/

        int ap_min = allow_FI[0][0];
        int bp_min = allow_FI[0][1];
        // int cp_min = allow_FI[0][2];
        int a_min = allow_FI[0][2];
        int b_min = allow_FI[0][3];
        // int c_min = allow_FI[0][5];

        int ap_max = allow_FI[1][0];
        int bp_max = allow_FI[1][1];
        // int cp_max = allow_FI[1][2];
        int a_max = allow_FI[1][2];
        int b_max = allow_FI[1][3];
        // int c_max = allow_FI[1][5];

        for (int ch = 0; ch < state_Tz.size(); ch++)
        {
            for (int i = 0; i < state_Tz[ch].size(); i++)
            {
                int a = state_Tz[ch][i].a;
                int b = state_Tz[ch][i].b;
                // int c = state[ch][i].c;
                if (a < ap_min || a > ap_max || b < bp_min || b > bp_max)
                {
                    int unuse;
                }
                else
                {
                    if (state_Tz[ch][i].F < 0)
                    {
                        state_Tz[ch][i].F = Flag;
                    }
                    else
                    {
                        state_Tz[ch][i].F += Flag;
                    }
                }
                if (a < a_min || a > a_max || b < b_min || b > b_max)
                {
                    int unuse;
                }
                else
                {
                    if (state_Tz[ch][i].I < 0)
                    {
                        state_Tz[ch][i].I = Flag;
                    }
                    else
                    {
                        state_Tz[ch][i].I += Flag;
                    }
                }
            }
        }
    }
    // Find j2max_sp
    int j2max_sp_t = 1;
    int sp_min = sp_min_t;
    int sp_max = sp_max_t;

    for (int i = sp_min; i <= sp_max; i++)
    {
        int j2 = sp_t.state_Tz[i].j_2;
        if (j2 > j2max_sp_t)
            j2max_sp_t = j2;
    }
    this->j2max_sp = j2max_sp_t;
}

void DoubleP::Delet_Sort_Tz()
{
    // call Select_FI_T first !!!
    // 1. Delete by .F = -1 && .I = -1
    // 2. Sort for index and channel
    //
    // Delete
    vector<vector<State_DP>> state_Tz_t;
    state_Tz_t = this->state_Tz;
    int chan_size = state_Tz_t.size();
    state_Tz.clear();
    state_Tz.resize(chan_size);

    for (int ch = 0; ch < chan_size; ch++)
    {
        int num_I = 0;
        int num_F = 0;
        for (int i = 0; i < state_Tz_t[ch].size(); i++)
        {
            if (state_Tz_t[ch][i].F > 0)
                num_F++;
            if (state_Tz_t[ch][i].I > 0)
                num_I++;
        }
        if (num_F > 0 && num_I > 0)
        {
            for (int i = 0; i < state_Tz_t[ch].size(); i++)
            {
                if (state_Tz_t[ch][i].F < 0 && state_Tz_t[ch][i].I < 0)
                    continue;
                state_Tz[ch].push_back(state_Tz_t[ch][i]);
            }
        }
    }
    this->sort_Tz();
}
//~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~start Triple
// Particle~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~//
void TripleP::build_Tz(SingleP &sp_t)
{
    int j2a_max = sp_t.l_max * 2 + 1;
    J2_max = 3 * j2a_max;
    int sp_size = sp_t.state_Tz.size();
    int chan_size = J2_max + 1;
    state_Tz.resize(chan_size);

    State_TP state_t;

    int chan_num = -1;
    for (int T_2 = 1; T_2 <= 3; T_2 = T_2 + 2)
    {
        for (int J_2 = 1; J_2 <= J2_max; J_2 = J_2 + 2)
        {
            chan_num++;
            int T2ab_min = 2;
            int T2ab_max = 2;
            if (T_2 == 1)
            {
                T2ab_min = 0;
            }
            int J2ab_min, J2ab_max;
            J2ab_min = std::max(0, J_2 - j2a_max);
            J2ab_max = J_2 + j2a_max;
            for (int T2ab = T2ab_min; T2ab <= T2ab_max; T2ab++)
            {
                for (int J2ab = J2ab_min; J2ab <= J2ab_max; J2ab = J2ab + 2)
                {
                    for (int a = 0; a < sp_size; a++)
                    {
                        for (int b = 0; b < sp_size; b++)
                        {
                            // for(int b=0;b<1;b++){
                            if (T2ab != std::abs(sp_t.state_Tz[a].tz_2 + sp_t.state_Tz[b].tz_2))
                                continue;
                            if (Tri(J2ab, sp_t.state_Tz[a].j_2, sp_t.state_Tz[b].j_2) != 1)
                                continue;
                            for (int c = 0; c < sp_size; c++)
                            {
                                // for(int c=0;c<1;c++){
                                if (std::abs(T2ab + sp_t.state_Tz[c].tz_2) != T_2)
                                    continue;
                                if (Tri(J2ab, sp_t.state_Tz[c].j_2, J_2) != 1)
                                    continue;
                                if (sp_t.state_Tz[a].l == 0 && sp_t.state_Tz[b].l == 0 && a == b && b == c)
                                    continue;
                                state_t.a = a;
                                state_t.b = b;
                                state_t.c = c;
                                state_t.Jab_2 = J2ab;
                                state_t.Tab_2z = T2ab;
                                state_t.J_2 = J_2;
                                state_t.T_2z = T_2;
                                state_t.E = sp_t.state_Tz[a].E + sp_t.state_Tz[b].E + sp_t.state_Tz[c].E;
                                state_t.Par = this->phase(state_t.E);
                                state_Tz[chan_num].push_back(state_t);
                            }
                        }
                    }
                }
            }
        }
    }

    for (int i = 0; i < chan_size; i++)
    {
        stable_sort(state_Tz[i].begin(), state_Tz[i].end(),
                    [](State_TP a, State_TP b)
                    {
                        return (100000 * a.Tab_2 + 10000 * a.Jab_2 + 1000 * a.E + 100 * a.a + a.b + 0.01 * a.c) <
                               (100000 * b.Tab_2 + 10000 * b.Jab_2 + 1000 * b.E + 100 * b.a + b.b + 0.01 * b.c);
                    });
        int index = 0;
        for (int j = 0; j < state_Tz[i].size(); j++)
        {
            state_Tz[i][j].index = index;
            index++;
        }
    }

    channel_Tz.resize(chan_size);

    for (int i = 0; i < chan_size; i++)
    {
        if (state_Tz[i].empty())
        {
            channel_Tz[i].num = 0;
            channel_Tz[i].J_2 = 0;
            channel_Tz[i].T_2 = 0;
            channel_Tz[i].E_min = 0;
            channel_Tz[i].E_max = 0;
        }
        else
        {
            channel_Tz[i].num = state_Tz[i].size();
            channel_Tz[i].J_2 = state_Tz[i][0].J_2;
            channel_Tz[i].T_2z = state_Tz[i][0].T_2z;
            int E_min = state_Tz[i][0].E;
            int E_max = state_Tz[i][0].E;
            for (int j = 0; j < state_Tz[i].size(); j++)
            {
                if (E_min > state_Tz[i][j].E)
                    E_min = state_Tz[i][j].E;
                if (E_max < state_Tz[i][j].E)
                    E_max = state_Tz[i][j].E;
            }
            channel_Tz[i].E_min = E_min;
            channel_Tz[i].E_max = E_max;
        }
    }

    // calulate JT2channel_Tz
}

void TripleP::build_Tz(SingleP &sp_t, int Emax_t)
{
    Emax = Emax_t;
    int j2a_max = sp_t.l_max * 2 + 1;
    J2_max = 3 * j2a_max;
    int sp_size = sp_t.state_Tz.size();
    int chan_size = (J2_max + 1) / 2;
    chan_size = chan_size * 4; // Tz = -3,-1,1,3
    state_Tz.resize(chan_size);

    State_TP state_t;

    int chan_num = -1;
    for (int T2z = -3; T2z <= 3; T2z = T2z + 2)
    {
        for (int J_2 = 1; J_2 <= J2_max; J_2 = J_2 + 2)
        {
            chan_num++;
            //  for (int J_2 = 1; J_2 <= J2_max; J_2 = J_2 + 2) {
            //    chan_num++;
            //    for (int T2z = -3; T2z <= 3; T2z = T2z + 2) {
            int T2abz_min = -2;
            int T2abz_max = 2;

            int J2ab_min, J2ab_max;
            J2ab_min = std::max(0, J_2 - j2a_max);
            J2ab_max = J_2 + j2a_max;
            for (int T2abz = T2abz_min; T2abz <= T2abz_max; T2abz = T2abz + 2)
            {
                for (int J2ab = J2ab_min; J2ab <= J2ab_max; J2ab = J2ab + 2)
                {
                    for (int a = 0; a < sp_size; a++)
                    {
                        if (sp_t.state_Tz[a].E > Emax)
                            continue;
                        for (int b = 0; b < sp_size; b++)
                        {
                            // for(int b=0; b<1; b++){
                            if (sp_t.state_Tz[a].E + sp_t.state_Tz[b].E > Emax)
                                continue;
                            if (T2abz != (sp_t.state_Tz[a].tz_2 + sp_t.state_Tz[b].tz_2))
                                continue;
                            if (Tri(J2ab, sp_t.state_Tz[a].j_2, sp_t.state_Tz[b].j_2) != 1)
                                continue;
                            for (int c = 0; c < sp_size; c++)
                            {
                                // for(int c=0; c<1; c++){
                                if (sp_t.state_Tz[a].E + sp_t.state_Tz[b].E + sp_t.state_Tz[c].E > Emax)
                                    continue;
                                if ((sp_t.state_Tz[a].tz_2 + sp_t.state_Tz[b].tz_2 + sp_t.state_Tz[c].tz_2) != T2z)
                                    continue;
                                if (Tri(J2ab, sp_t.state_Tz[c].j_2, J_2) != 1)
                                    continue;
                                if (sp_t.state_Tz[a].l == 0 && sp_t.state_Tz[b].l == 0 && a == b && b == c)
                                    continue;
                                state_t.I = -1;
                                state_t.F = -1;
                                state_t.Ecut_Flag = -1;
                                state_t.a = a;
                                state_t.b = b;
                                state_t.c = c;
                                state_t.Jab_2 = J2ab;
                                state_t.Tab_2z = T2abz;
                                state_t.J_2 = J_2;
                                state_t.T_2z = T2z;
                                state_t.E = sp_t.state_Tz[a].E + sp_t.state_Tz[b].E + sp_t.state_Tz[c].E;
                                state_t.Par = this->phase(state_t.E);
                                state_Tz[chan_num].push_back(state_t);
                            }
                        }
                    }
                }
            }
        }
    }

    for (int i = 0; i < chan_size; i++)
    {
        stable_sort(state_Tz[i].begin(), state_Tz[i].end(),
                    [](State_TP a, State_TP b)
                    {
                        return (100000 * a.E + 10000 * a.Jab_2 + 100 * a.a + a.b + 0.01 * a.c + 0.001 * a.Tab_2z +
                                0.0001 * a.T_2z) < (100000 * b.E + 10000 * b.Jab_2 + 100 * b.a + b.b + 0.01 * b.c +
                                                    0.001 * b.Tab_2z + 0.0001 * b.T_2z);
                    });
        int index = 0;
        for (int j = 0; j < state_Tz[i].size(); j++)
        {
            state_Tz[i][j].index = index;
            index++;
        }
    }

    channel_Tz.resize(chan_size);

    for (int i = 0; i < chan_size; i++)
    {
        if (state_Tz[i].empty())
        {
            channel_Tz[i].num = 0;
            channel_Tz[i].J_2 = 0;
            channel_Tz[i].T_2z = 0;
            channel_Tz[i].E_min = 0;
            channel_Tz[i].E_max = 0;
        }
        else
        {
            channel_Tz[i].num = state_Tz[i].size();
            channel_Tz[i].J_2 = state_Tz[i][0].J_2;
            channel_Tz[i].T_2z = state_Tz[i][0].T_2z;
            int E_min = state_Tz[i][0].E;
            int E_max = state_Tz[i][0].E;
            for (int j = 0; j < state_Tz[i].size(); j++)
            {
                if (E_min > state_Tz[i][j].E)
                    E_min = state_Tz[i][j].E;
                if (E_max < state_Tz[i][j].E)
                    E_max = state_Tz[i][j].E;
            }
            channel_Tz[i].E_min = E_min;
            channel_Tz[i].E_max = E_max;
        }
    }

    // mark the indexE
    for (int i = 0; i < chan_size; i++)
    {
        int Emin = channel_Tz[i].E_min;
        int Emax = channel_Tz[i].E_max;
        channel_Tz[i].indexE.resize(Emax + 1);
        channel_Tz[i].indexE_beg.resize(Emax + 1);
        int flag = 1;
        for (int j = 0; j < state_Tz[i].size(); j++)
        {
            channel_Tz[i].indexE[state_Tz[i][j].E] = state_Tz[i][j].index;
        }
        for (int E = Emin; E <= Emax; E++)
        {
            int indexE_beg = 0;
            for (int j = 0; j < state_Tz[i].size(); j++)
            {
                if (state_Tz[i][j].E == E)
                {
                    indexE_beg = j;
                    break;
                }
            }
            channel_Tz[i].indexE_beg[E] = indexE_beg;
        }
    }
}

void TripleP::build_Tz(SingleP &sp_t, int a_beg, int a_end, int b_beg, int b_end, int c_beg, int c_end)
{

    // Emax = Emax_t;
    int j2a_max_a = 1;
    int j2a_max_b = 1;
    int j2a_max_c = 1;

    for (int a = a_beg; a <= a_end; a++)
    {
        int j2_t = sp_t.state_Tz[a].j_2;
        if (j2_t > j2a_max_a)
            j2a_max_a = j2_t;
    }
    for (int b = b_beg; b <= b_end; b++)
    {
        int j2_t = sp_t.state_Tz[b].j_2;
        if (j2_t > j2a_max_b)
            j2a_max_b = j2_t;
    }
    for (int c = c_beg; c <= c_end; c++)
    {
        int j2_t = sp_t.state_Tz[c].j_2;
        if (j2_t > j2a_max_c)
            j2a_max_c = j2_t;
    }

    J2_max = j2a_max_a + j2a_max_b + j2a_max_c;
    int chan_size = (J2_max + 1) / 2;
    chan_size = chan_size * 4; // Tz = -3,-1,1,3
    state_Tz.resize(chan_size);
    State_TP state_t;

    int chan_num = -1;
    for (int T2z = -3; T2z <= 3; T2z = T2z + 2)
    {
        for (int J_2 = 1; J_2 <= J2_max; J_2 = J_2 + 2)
        {
            chan_num++;

            int T2abz_min = -2;
            int T2abz_max = 2;

            int J2ab_min, J2ab_max;
            J2ab_min = 0;
            J2ab_max = J_2 + j2a_max_c;
            for (int T2abz = T2abz_min; T2abz <= T2abz_max; T2abz = T2abz + 2)
            {
                for (int J2ab = J2ab_min; J2ab <= J2ab_max; J2ab = J2ab + 2)
                {
                    for (int a = a_beg; a <= a_end; a++)
                    {
                        for (int b = b_beg; b <= b_end; b++)
                        {
                            if (T2abz != (sp_t.state_Tz[a].tz_2 + sp_t.state_Tz[b].tz_2))
                                continue;
                            if (Tri(J2ab, sp_t.state_Tz[a].j_2, sp_t.state_Tz[b].j_2) != 1)
                                continue;
                            for (int c = c_beg; c <= c_end; c++)
                            {
                                if ((sp_t.state_Tz[a].tz_2 + sp_t.state_Tz[b].tz_2 + sp_t.state_Tz[c].tz_2) != T2z)
                                    continue;
                                if (Tri(J2ab, sp_t.state_Tz[c].j_2, J_2) != 1)
                                    continue;
                                if (sp_t.state_Tz[a].l == 0 && sp_t.state_Tz[b].l == 0 && a == b && b == c)
                                    continue;

                                state_t.I = -1;
                                state_t.F = -1;
                                state_t.Ecut_Flag = -1;
                                state_t.a = a;
                                state_t.b = b;
                                state_t.c = c;
                                state_t.Jab_2 = J2ab;
                                state_t.Tab_2z = T2abz;
                                state_t.J_2 = J_2;
                                state_t.T_2z = T2z;
                                state_t.E = sp_t.state_Tz[a].E + sp_t.state_Tz[b].E + sp_t.state_Tz[c].E;
                                state_t.Par = this->phase(state_t.E);
                                state_Tz[chan_num].push_back(state_t);
                            }
                        }
                    }
                }
            }
        }
    }

    for (int i = 0; i < chan_size; i++)
    {
        stable_sort(state_Tz[i].begin(), state_Tz[i].end(),
                    [](State_TP a, State_TP b)
                    {
                        return (100000 * a.E + 10000 * a.Jab_2 + 100 * a.a + a.b + 0.01 * a.c + 0.001 * a.Tab_2z +
                                0.0001 * a.T_2z) < (100000 * b.E + 10000 * b.Jab_2 + 100 * b.a + b.b + 0.01 * b.c +
                                                    0.001 * b.Tab_2z + 0.0001 * b.T_2z);
                    });
        int index = 0;
        for (int j = 0; j < state_Tz[i].size(); j++)
        {
            state_Tz[i][j].index = index;
            index++;
        }
    }

    // aLL_size
    int all_size_Tz_t = 0;
    for (int i = 0; i < chan_size; i++)
    {
        all_size_Tz += chan_size;
    }
    this->all_size_Tz = all_size_Tz_t;

    channel_Tz.resize(chan_size);

    for (int i = 0; i < chan_size; i++)
    {
        if (state_Tz[i].empty())
        {
            channel_Tz[i].num = 0;
            channel_Tz[i].J_2 = 0;
            channel_Tz[i].T_2z = 0;
            channel_Tz[i].E_min = 0;
            channel_Tz[i].E_max = 0;
        }
        else
        {
            channel_Tz[i].num = state_Tz[i].size();
            channel_Tz[i].J_2 = state_Tz[i][0].J_2;
            channel_Tz[i].T_2z = state_Tz[i][0].T_2z;
            int E_min = state_Tz[i][0].E;
            int E_max = state_Tz[i][0].E;
            for (int j = 0; j < state_Tz[i].size(); j++)
            {
                if (E_min > state_Tz[i][j].E)
                    E_min = state_Tz[i][j].E;
                if (E_max < state_Tz[i][j].E)
                    E_max = state_Tz[i][j].E;
            }
            channel_Tz[i].E_min = E_min;
            channel_Tz[i].E_max = E_max;
        }
    }

    // mark the indexE
    for (int i = 0; i < chan_size; i++)
    {
        int Emin = channel_Tz[i].E_min;
        int Emax = channel_Tz[i].E_max;
        channel_Tz[i].indexE.resize(Emax + 1);
        channel_Tz[i].indexE_beg.resize(Emax + 1);
        int flag = 1;
        for (int j = 0; j < state_Tz[i].size(); j++)
        {
            channel_Tz[i].indexE[state_Tz[i][j].E] = state_Tz[i][j].index;
        }
        for (int E = Emin; E <= Emax; E++)
        {
            int indexE_beg = 0;
            for (int j = 0; j < state_Tz[i].size(); j++)
            {
                if (state_Tz[i][j].E == E)
                {
                    indexE_beg = j;
                    break;
                }
            }
            channel_Tz[i].indexE_beg[E] = indexE_beg;
        }
    } /**/
}

void TripleP::build_TzM(SingleP &SP, int Emax_t)
{
    Emax = Emax_t;
    State_TPM state_t;
    int size = SP.state_TzM.size();
    for (int a = 0; a < size; a++)
    {
        for (int b = 0; b < size; b++)
        {
            if (b == a)
                continue;
            int Tab_2z = SP.state_TzM[a].tz_2 + SP.state_TzM[b].tz_2;
            int Jab_2m = SP.state_TzM[a].m_2 + SP.state_TzM[b].m_2;
            for (int c = 0; c < size; c++)
            {
                if (c == b || c == a)
                    continue;
                int T_2z = Tab_2z + SP.state_TzM[c].tz_2;
                int J_2m = Jab_2m + SP.state_TzM[c].m_2;
                int E = SP.state_TzM[a].E + SP.state_TzM[b].E + SP.state_TzM[c].E;
                state_t.a_m = a;
                state_t.b_m = b;
                state_t.c_m = c;
                state_t.Jab_2m = Jab_2m;
                state_t.Tab_2z = Tab_2z;
                state_t.J_2m = J_2m;
                state_t.T_2z = T_2z;
                state_t.E = E;
                state_TzM.push_back(state_t);
            }
        }
    }
    stable_sort(state_TzM.begin(), state_TzM.end(),
                [](State_TPM a, State_TPM b)
                {
                    return (1000000 * a.E + 100000 * a.T_2z + 10000 * a.J_2m + 1000 * a.a_m + 10 * a.b_m + 0.1 * a.c_m +
                            0.01 * a.Tab_2z + 0.001 * a.Jab_2m) <
                           (1000000 * b.E + 100000 * b.T_2z + 10000 * b.J_2m + 1000 * b.a_m + 10 * b.b_m + 0.1 * b.c_m +
                            0.01 * b.Tab_2z + 0.001 * b.Jab_2m);
                });
    for (int i = 0; i < state_TzM.size(); i++)
    {
        state_TzM[i].index = i;
    }
}

void TripleP::build_T(SingleP &sp_t, int Emax_t)
{
    Emax = Emax_t;
    int j2a_max = sp_t.l_max * 2 + 1;
    J2_max = 3 * j2a_max;
    int sp_size = sp_t.state.size();
    int chan_size = J2_max + 1;
    state.resize(chan_size);

    State_TP state_t;

    int chan_num = -1;
    for (int T_2 = 1; T_2 <= 3; T_2 = T_2 + 2)
    {
        for (int J_2 = 1; J_2 <= J2_max; J_2 = J_2 + 2)
        {
            chan_num++;
            int T2ab_min = 2;
            int T2ab_max = 2;
            if (T_2 == 1)
            {
                T2ab_min = 0;
            }
            int J2ab_min, J2ab_max;
            J2ab_min = std::max(0, J_2 - j2a_max);
            J2ab_max = J_2 + j2a_max;
            for (int T2ab = T2ab_min; T2ab <= T2ab_max; T2ab = T2ab + 2)
            {
                // szhang 20210426        for (int T_2z = -T_2; T_2z <= T_2; T_2z = T_2z + 2) {
                // cout<<T_2z<<endl;
                for (int J2ab = J2ab_min; J2ab <= J2ab_max; J2ab = J2ab + 2)
                {
                    for (int a = 0; a < sp_size; a++)
                    {
                        // for(int a=0; a<1; a++){
                        if (sp_t.state[a].E > Emax)
                            continue;
                        for (int b = 0; b < sp_size; b++)
                        {
                            // for(int b=0; b<1; b++){
                            if (sp_t.state[a].E + sp_t.state[b].E > Emax)
                                continue;
                            if (Tri(J2ab, sp_t.state[a].j_2, sp_t.state[b].j_2) != 1)
                                continue;
                            for (int c = 0; c < sp_size; c++)
                            {
                                // for(int c=0; c<1; c++){
                                if (sp_t.state[a].E + sp_t.state[b].E + sp_t.state[c].E > Emax)
                                    continue;

                                if (Tri(J2ab, sp_t.state[c].j_2, J_2) != 1)
                                    continue;
                                //                  if (sp_t.state[a].l == 0 && sp_t.state[b].l == 0 && a == b &&
                                //                      b == c && std::abs(T_2z) == 3)
                                //                    continue;

                                state_t.I = -1;
                                state_t.F = -1;
                                state_t.Ecut_Flag = -1;
                                state_t.a = a;
                                state_t.b = b;
                                state_t.c = c;
                                state_t.Jab_2 = J2ab;
                                state_t.Tab_2 = T2ab;
                                state_t.J_2 = J_2;
                                state_t.T_2 = T_2;
                                //                  state_t.T_2z = T_2z;
                                state_t.T_2z = 0;
                                state_t.E = sp_t.state[a].E + sp_t.state[b].E + sp_t.state[c].E;
                                state_t.Par = this->phase(state_t.E);
                                state[chan_num].push_back(state_t);
                            }
                        }
                    }
                    //          }
                }
            }
        }
    }

    for (int i = 0; i < chan_size; i++)
    {
        stable_sort(state[i].begin(), state[i].end(),
                    [](State_TP a, State_TP b)
                    {
                        return (1000000 * a.E + 100000 * a.Tab_2 + 10000 * a.Jab_2 + 100 * a.a + a.b + 0.01 * a.c +
                                0.001 * a.T_2z) < (1000000 * b.E + 100000 * b.Tab_2 + 10000 * b.Jab_2 + 100 * b.a +
                                                   b.b + 0.01 * b.c + 0.001 * b.T_2z);
                    });
        int index = 0;
        for (int j = 0; j < state[i].size(); j++)
        {
            state[i][j].index = index;
            index++;
        }
    }

    channel.resize(chan_size);

    for (int i = 0; i < chan_size; i++)
    {
        if (state[i].empty())
        {
            channel[i].num = 0;
            channel[i].J_2 = 0;
            channel[i].T_2 = 0;
            channel[i].E_min = 0;
            channel[i].E_max = 0;
        }
        else
        {
            channel[i].num = state[i].size();
            channel[i].J_2 = state[i][0].J_2;
            channel[i].T_2 = state[i][0].T_2;
            int E_min = state[i][0].E;
            int E_max = state[i][0].E;
            for (int j = 0; j < state[i].size(); j++)
            {
                if (E_min > state[i][j].E)
                    E_min = state[i][j].E;
                if (E_max < state[i][j].E)
                    E_max = state[i][j].E;
            }
            channel[i].E_min = E_min;
            channel[i].E_max = E_max;
        }
    }

    // mark the indexE
    for (int i = 0; i < chan_size; i++)
    {
        int Emin = channel[i].E_min;
        int Emax = channel[i].E_max;
        channel[i].indexE.resize(Emax + 1);
        channel[i].indexE_beg.resize(Emax + 1);
        int flag = 1;
        for (int j = 0; j < state[i].size(); j++)
        {
            channel[i].indexE[state[i][j].E] = state[i][j].index;
        }
        for (int E = Emin; E <= Emax; E++)
        {
            int indexE_beg = 0;
            for (int j = 0; j < state[i].size(); j++)
            {
                if (state[i][j].E == E)
                {
                    indexE_beg = j;
                    break;
                }
            }
            channel[i].indexE_beg[E] = indexE_beg;
        }
    }

    // calulate JT2channel
    JT2channel.resize(2); // 0: T=0.5; 1:T=1.5
    for (int i = 0; i <= 1; i++)
    {
        int T_2 = i * 2 + 1;
        JT2channel[i].resize(J2_max + 1);
        for (int j = 0; j < JT2channel[i].size(); j++)
            JT2channel[i][j] = -1;
        for (int J2 = 1; J2 <= J2_max; J2 = J2 + 2)
        {
            for (int k = 0; k < channel.size(); k++)
            {
                if (channel[k].T_2 == T_2 && channel[k].J_2 == J2)
                {
                    JT2channel[i][J2] = k;
                    break;
                }
            }
        }
    }
}

void TripleP::build_T_standard_NO(SingleP &sp_t, int Emax_t)
{
    Emax = Emax_t;
    int j2a_max = sp_t.l_max * 2 + 1;
    J2_max = 3 * j2a_max;
    int sp_size = sp_t.state.size();
    int chan_size = J2_max + 1;
    state.resize(chan_size);

    State_TP state_t;

    int chan_num = -1;
    for (int T_2 = 1; T_2 <= 3; T_2 = T_2 + 2)
    {
#pragma omp parallel for
        for (int J_2 = 1; J_2 <= J2_max; J_2 = J_2 + 2)
        {
            //      chan_num++;
            chan_num = (J_2 - 1) / 2;

            int T2ab_min = 2;
            int T2ab_max = 2;
            if (T_2 == 1)
            {
                T2ab_min = 0;
            }
            int J2ab_min, J2ab_max;
            J2ab_min = std::max(0, J_2 - j2a_max);
            J2ab_max = J_2 + j2a_max;
            for (int T2ab = T2ab_min; T2ab <= T2ab_max; T2ab = T2ab + 2)
            {
                for (int T_2z = -T_2; T_2z <= T_2; T_2z = T_2z + 2)
                {
                    // cout<<T_2z<<endl;
                    for (int J2ab = J2ab_min; J2ab <= J2ab_max; J2ab = J2ab + 2)
                    {
                        for (int a = 0; a < sp_size; a++)
                        {
                            // for(int a=0; a<1; a++){
                            if (sp_t.state[a].E > Emax)
                                continue;
                            // szhang
                            for (int b = a; b < sp_size; b++)
                            {
                                // for(int b=0; b<1; b++){
                                if (sp_t.state[a].E + sp_t.state[b].E > Emax)
                                    continue;
                                if (Tri(J2ab, sp_t.state[a].j_2, sp_t.state[b].j_2) != 1)
                                    continue;
                                for (int c = 0; c < sp_size; c++)
                                {
                                    // for(int c=0; c<1; c++){
                                    if (sp_t.state[a].E + sp_t.state[b].E + sp_t.state[c].E > Emax)
                                        continue;

                                    if (Tri(J2ab, sp_t.state[c].j_2, J_2) != 1)
                                        continue;
                                    if (sp_t.state[a].l == 0 && sp_t.state[b].l == 0 && a == b && b == c &&
                                        std::abs(T_2z) == 3)
                                        continue;
                                    state_t.a = a;
                                    state_t.b = b;
                                    state_t.c = c;
                                    state_t.Jab_2 = J2ab;
                                    state_t.Tab_2 = T2ab;
                                    state_t.J_2 = J_2;
                                    state_t.T_2 = T_2;
                                    state_t.T_2z = T_2z;
                                    state_t.E = sp_t.state[a].E + sp_t.state[b].E + sp_t.state[c].E;
                                    state_t.Par = this->phase(state_t.E);
                                    state[chan_num].push_back(state_t);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    for (int i = 0; i < chan_size; i++)
    {
        stable_sort(state[i].begin(), state[i].end(),
                    [](State_TP a, State_TP b)
                    {
                        return (1000000 * a.E + 100000 * a.Tab_2 + 10000 * a.Jab_2 + 100 * a.a + a.b + 0.01 * a.c +
                                0.001 * a.T_2z) < (1000000 * b.E + 100000 * b.Tab_2 + 10000 * b.Jab_2 + 100 * b.a +
                                                   b.b + 0.01 * b.c + 0.001 * b.T_2z);
                    });
        int index = 0;
        for (int j = 0; j < state[i].size(); j++)
        {
            state[i][j].index = index;
            index++;
        }
    }

    channel.resize(chan_size);

    for (int i = 0; i < chan_size; i++)
    {
        if (state[i].empty())
        {
            channel[i].num = 0;
            channel[i].J_2 = 0;
            channel[i].T_2 = 0;
            channel[i].E_min = 0;
            channel[i].E_max = 0;
        }
        else
        {
            channel[i].num = state[i].size();
            channel[i].J_2 = state[i][0].J_2;
            channel[i].T_2 = state[i][0].T_2;
            int E_min = state[i][0].E;
            int E_max = state[i][0].E;
            for (int j = 0; j < state[i].size(); j++)
            {
                if (E_min > state[i][j].E)
                    E_min = state[i][j].E;
                if (E_max < state[i][j].E)
                    E_max = state[i][j].E;
            }
            channel[i].E_min = E_min;
            channel[i].E_max = E_max;
        }
    }

    // mark the indexE
    for (int i = 0; i < chan_size; i++)
    {
        int Emin = channel[i].E_min;
        int Emax = channel[i].E_max;
        channel[i].indexE.resize(Emax + 1);
        channel[i].indexE_beg.resize(Emax + 1);
        int flag = 1;
        for (int j = 0; j < state[i].size(); j++)
        {
            channel[i].indexE[state[i][j].E] = state[i][j].index;
        }
        for (int E = Emin; E <= Emax; E++)
        {
            int indexE_beg = 0;
            for (int j = 0; j < state[i].size(); j++)
            {
                if (state[i][j].E == E)
                {
                    indexE_beg = j;
                    break;
                }
            }
            channel[i].indexE_beg[E] = indexE_beg;
        }
    }

    // calulate JT2channel
    JT2channel.resize(2); // 0: T=0.5; 1:T=1.5
    for (int i = 0; i <= 1; i++)
    {
        int T_2 = i * 2 + 1;
        JT2channel[i].resize(J2_max + 1);
        for (int j = 0; j < JT2channel[i].size(); j++)
            JT2channel[i][j] = -1;
        for (int J2 = 1; J2 <= J2_max; J2 = J2 + 2)
        {
            for (int k = 0; k < channel.size(); k++)
            {
                if (channel[k].T_2 == T_2 && channel[k].J_2 == J2)
                {
                    JT2channel[i][J2] = k;
                    break;
                }
            }
        }
    }
}

// szhang a>=b>=c
void TripleP::build_T_standard(SingleP &sp_t, int Emax_t)
{
    Emax = Emax_t;
    int j2a_max = sp_t.l_max * 2 + 1;
    J2_max = 3 * j2a_max;
    int sp_size = sp_t.state.size();
    int chan_size = J2_max + 1;
    state.resize(chan_size);

    State_TP state_t;

    int chan_num = -1;
    for (int T_2 = 1; T_2 <= 3; T_2 = T_2 + 2)
    {
        for (int J_2 = 1; J_2 <= J2_max; J_2 = J_2 + 2)
        {
            chan_num++;
            int T2ab_min = 2;
            int T2ab_max = 2;
            if (T_2 == 1)
            {
                T2ab_min = 0;
            }
            int J2ab_min, J2ab_max;
            J2ab_min = std::max(0, J_2 - j2a_max);
            J2ab_max = J_2 + j2a_max;
            for (int T2ab = T2ab_min; T2ab <= T2ab_max; T2ab = T2ab + 2)
            {
                // szhang 20210426
                //	for (int T_2z = -T_2; T_2z <= T_2; T_2z = T_2z + 2) {
                // cout<<T_2z<<endl;
                for (int J2ab = J2ab_min; J2ab <= J2ab_max; J2ab = J2ab + 2)
                {
                    for (int a = 0; a < sp_size; a++)
                    {
                        // for(int a=0; a<1; a++){
                        if (sp_t.state[a].E > Emax)
                            continue;
                        // szhang
                        for (int b = 0; b <= a; b++)
                        {
                            // for(int b=0; b<1; b++){
                            if (sp_t.state[a].E + sp_t.state[b].E > Emax)
                                continue;
                            if (Tri(J2ab, sp_t.state[a].j_2, sp_t.state[b].j_2) != 1)
                                continue;
                            for (int c = 0; c <= b; c++)
                            {
                                // for(int c=0; c<1; c++){
                                if (sp_t.state[a].E + sp_t.state[b].E + sp_t.state[c].E > Emax)
                                    continue;

                                if (Tri(J2ab, sp_t.state[c].j_2, J_2) != 1)
                                    continue;
                                //                  if (sp_t.state[a].l == 0 && sp_t.state[b].l == 0 && a == b &&
                                //                      b == c && std::abs(T_2z) == 3)
                                //                    continue;
                                state_t.I = -1;
                                state_t.F = -1;
                                state_t.Ecut_Flag = -1;
                                state_t.a = a;
                                state_t.b = b;
                                state_t.c = c;
                                state_t.Jab_2 = J2ab;
                                state_t.Tab_2 = T2ab;
                                state_t.J_2 = J_2;
                                state_t.T_2 = T_2;
                                state_t.T_2z = 0;
                                state_t.E = sp_t.state[a].E + sp_t.state[b].E + sp_t.state[c].E;
                                state_t.Par = this->phase(state_t.E);
                                state[chan_num].push_back(state_t);
                            }
                        }
                    }
                    //          }
                }
            }
        }
    }

    for (int i = 0; i < chan_size; i++)
    {
        stable_sort(state[i].begin(), state[i].end(),
                    [](State_TP a, State_TP b)
                    {
                        return (1000000 * a.E + 100000 * a.Tab_2 + 10000 * a.Jab_2 + 100 * a.a + a.b + 0.01 * a.c +
                                0.001 * a.T_2z) < (1000000 * b.E + 100000 * b.Tab_2 + 10000 * b.Jab_2 + 100 * b.a +
                                                   b.b + 0.01 * b.c + 0.001 * b.T_2z);
                    });
        int index = 0;
        for (int j = 0; j < state[i].size(); j++)
        {
            state[i][j].index = index;
            index++;
        }
    }

    channel.resize(chan_size);

    for (int i = 0; i < chan_size; i++)
    {
        if (state[i].empty())
        {
            channel[i].num = 0;
            channel[i].J_2 = 0;
            channel[i].T_2 = 0;
            channel[i].E_min = 0;
            channel[i].E_max = 0;
        }
        else
        {
            channel[i].num = state[i].size();
            channel[i].J_2 = state[i][0].J_2;
            channel[i].T_2 = state[i][0].T_2;
            int E_min = state[i][0].E;
            int E_max = state[i][0].E;
            for (int j = 0; j < state[i].size(); j++)
            {
                if (E_min > state[i][j].E)
                    E_min = state[i][j].E;
                if (E_max < state[i][j].E)
                    E_max = state[i][j].E;
            }
            channel[i].E_min = E_min;
            channel[i].E_max = E_max;
        }
    }

    // mark the indexE
    for (int i = 0; i < chan_size; i++)
    {
        int Emin = channel[i].E_min;
        int Emax = channel[i].E_max;
        channel[i].indexE.resize(Emax + 1);
        channel[i].indexE_beg.resize(Emax + 1);
        int flag = 1;
        for (int j = 0; j < state[i].size(); j++)
        {
            channel[i].indexE[state[i][j].E] = state[i][j].index;
        }
        for (int E = Emin; E <= Emax; E++)
        {
            int indexE_beg = 0;
            for (int j = 0; j < state[i].size(); j++)
            {
                if (state[i][j].E == E)
                {
                    indexE_beg = j;
                    break;
                }
            }
            channel[i].indexE_beg[E] = indexE_beg;
        }
    }

    // calulate JT2channel
    JT2channel.resize(2); // 0: T=0.5; 1:T=1.5
    for (int i = 0; i <= 1; i++)
    {
        int T_2 = i * 2 + 1;
        JT2channel[i].resize(J2_max + 1);
        for (int j = 0; j < JT2channel[i].size(); j++)
            JT2channel[i][j] = -1;
        for (int J2 = 1; J2 <= J2_max; J2 = J2 + 2)
        {
            for (int k = 0; k < channel.size(); k++)
            {
                if (channel[k].T_2 == T_2 && channel[k].J_2 == J2)
                {
                    JT2channel[i][J2] = k;
                    break;
                }
            }
        }
    }
}

void TripleP::build_T(SingleP &sp_t, int a_beg, int a_end, int b_beg, int b_end, int c_beg, int c_end)
{
    int Ea = 2 * sp_t.state[a_end].n + sp_t.state[a_end].l;
    int Eb = 2 * sp_t.state[b_end].n + sp_t.state[b_end].l;
    int Ec = 2 * sp_t.state[c_end].n + sp_t.state[c_end].l;
    Emax = Ea + Eb + Ec;
    int j2a_max = sp_t.l_max * 2 + 1;
    J2_max = 3 * j2a_max;
    // int sp_size = sp_t.state.size();
    int chan_size = J2_max + 1;
    state.resize(chan_size);

    State_TP state_t;

    int chan_num = 0;
    //#pragma omp parallel for
    for (int T_2 = 1; T_2 <= 3; T_2 = T_2 + 2)
    {
        // szhang
        //#pragma omp parallel for
        for (int J_2 = 1; J_2 <= J2_max; J_2 = J_2 + 2)
        {
            // chan_num++;
            int T2ab_min = 2;
            int T2ab_max = 2;
            if (T_2 == 1)
            {
                T2ab_min = 0;
            }
            int J2ab_min, J2ab_max;
            J2ab_min = std::max(0, J_2 - j2a_max);
            J2ab_max = J_2 + j2a_max;
            for (int T2ab = T2ab_min; T2ab <= T2ab_max; T2ab = T2ab + 2)
            {
                // for (int T_2z = -T_2; T_2z <= T_2; T_2z = T_2z + 2) {
                // cout<<T_2z<<endl;
                for (int J2ab = J2ab_min; J2ab <= J2ab_max; J2ab = J2ab + 2)
                {
                    for (int a = a_beg; a <= a_end; a++)
                    {
                        // for(int a=0; a<1; a++){
                        // if(sp_t.state[a].E>Emax)continue;
                        for (int b = b_beg; b <= b_end; b++)
                        {
                            // for(int b=0; b<1; b++){
                            // if(sp_t.state[a].E+sp_t.state[b].E>Emax)continue;
                            if (Tri(J2ab, sp_t.state[a].j_2, sp_t.state[b].j_2) != 1)
                                continue;
                            for (int c = c_beg; c <= c_end; c++)
                            {
                                // for(int c=0; c<1; c++){
                                // if(sp_t.state[a].E+sp_t.state[b].E+sp_t.state[c].E>Emax)continue;

                                if (Tri(J2ab, sp_t.state[c].j_2, J_2) != 1)
                                    continue;
                                /*if (sp_t.state[a].l == 0 && sp_t.state[b].l == 0 && a == b
                                  && b == c && std::abs(T_2z) == 3) continue;*/
                                state_t.I = -1;
                                state_t.F = -1;
                                state_t.Ecut_Flag = -1;
                                state_t.a = a;
                                state_t.b = b;
                                state_t.c = c;
                                state_t.Jab_2 = J2ab;
                                state_t.Tab_2 = T2ab;
                                state_t.J_2 = J_2;
                                state_t.T_2 = T_2;
                                state_t.T_2z = 0;
                                state_t.E = sp_t.state[a].E + sp_t.state[b].E + sp_t.state[c].E;
                                state_t.Par = this->phase(state_t.E);
                                state[chan_num].push_back(state_t);
                            }
                        }
                        //}
                    }
                }
            }
            if (state[chan_num].empty())
                chan_num++;
        }
    }

    for (int i = 0; i < chan_size; i++)
    {
        stable_sort(state[i].begin(), state[i].end(),
                    [](State_TP a, State_TP b)
                    {
                        return (1000000 * a.E + 100000 * a.Tab_2 + 10000 * a.Jab_2 + 100 * a.a + a.b + 0.01 * a.c +
                                0.001 * a.T_2z) < (1000000 * b.E + 100000 * b.Tab_2 + 10000 * b.Jab_2 + 100 * b.a +
                                                   b.b + 0.01 * b.c + 0.001 * b.T_2z);
                    });
        int index = 0;
        for (int j = 0; j < state[i].size(); j++)
        {
            state[i][j].index = index;
            index++;
        }
    }
    // cout<<"good--?"<<endl;
    auto it = state.begin();
    while (it != state.end())
    {
        if (it->empty())
        {
            it = state.erase(it);
        }
        else
        {
            it++;
        }
    }
    chan_size = state.size();

    int all_size_T_t = 0;
    for (int i = 0; i < chan_size; i++)
    {
        all_size_T_t += state[i].size();
    }
    this->all_size_T = all_size_T_t;
    /*
      channel.resize(chan_size);

      for (int i = 0; i < chan_size; i++) {
        if (state[i].empty()) {
          channel[i].num = 0;
          channel[i].J_2 = 0;
          channel[i].T_2 = 0;
          channel[i].E_min = 0;
          channel[i].E_max = 0;
          // channel.erase(i);
        } else {
          channel[i].num = state[i].size();
          channel[i].J_2 = state[i][0].J_2;
          channel[i].T_2 = state[i][0].T_2;
          int E_min = state[i][0].E;
          int E_max = state[i][0].E;
          for (int j = 0; j < state[i].size(); j++) {
            if (E_min > state[i][j].E)
              E_min = state[i][j].E;
            if (E_max < state[i][j].E)
              E_max = state[i][j].E;
          }
          channel[i].E_min = E_min;
          channel[i].E_max = E_max;
        }
      }

      // mark the indexE
      for (int i = 0; i < chan_size; i++) {
        int Emin = channel[i].E_min;
        int Emax = channel[i].E_max;
        channel[i].indexE.resize(Emax + 1);
        channel[i].indexE_beg.resize(Emax + 1);
        int flag = 1;
        for (int j = 0; j < state[i].size(); j++) {
          channel[i].indexE[state[i][j].E] = state[i][j].index;
        }
        for (int E = Emin; E <= Emax; E++) {
          int indexE_beg = 0;
          for (int j = 0; j < state[i].size(); j++) {
            if (state[i][j].E == E) {
              indexE_beg = j;
              break;
            }
          }
          channel[i].indexE_beg[E] = indexE_beg;
        }
      }

      // calulate JT2channel
      JT2channel.resize(2); // 0: T=0.5; 1:T=1.5
      for (int i = 0; i <= 1; i++) {
        int T_2 = i * 2 + 1;
        JT2channel[i].resize(J2_max + 1);
        for (int j = 0; j < JT2channel[i].size(); j++)
          JT2channel[i][j] = -1;
        for (int J2 = 1; J2 <= J2_max; J2 = J2 + 2) {
          for (int k = 0; k < channel.size(); k++) {
            if (channel[k].T_2 == T_2 && channel[k].J_2 == J2) {
              JT2channel[i][J2] = k;
              break;
            }
          }
        }
      }

      // Find j2max_sp
      int j2max_sp_t = 1;
      int sp_min = std::min(a_beg, b_beg);
      sp_min = std::min(sp_min, c_beg);

      int sp_max = std::max(a_end, b_end);
      sp_max = std::max(sp_max, c_end);
      for (int i = sp_min; i <= sp_max; i++) {
        int j2 = sp_t.state[i].j_2;
        if (j2 > j2max_sp_t)
          j2max_sp_t = j2;
      }
      this->j2max_sp = j2max_sp_t;
      // Find J2_max
      int J2_max_t = 1;
      for (int i = 0; i < chan_size; i++) {
        if (channel[i].J_2 > J2_max_t)
          J2_max_t = channel[i].J_2;
      }
      this->J2_max_TP = J2_max_t;/**/
}

// szhang a<=b
void TripleP::build_T_standard_NO(SingleP &sp_t, int a_beg, int a_end, int b_beg, int b_end, int c_beg, int c_end)
{
    int Ea = 2 * sp_t.state[a_end].n + sp_t.state[a_end].l;
    int Eb = 2 * sp_t.state[b_end].n + sp_t.state[b_end].l;
    int Ec = 2 * sp_t.state[c_end].n + sp_t.state[c_end].l;
    Emax = Ea + Eb + Ec;
    int j2a_max = sp_t.l_max * 2 + 1;
    J2_max = 3 * j2a_max;
    // int sp_size = sp_t.state.size();
    int chan_size = J2_max + 1;
    state.resize(chan_size);

    State_TP state_t;

    int chan_num = 0;
    for (int T_2 = 1; T_2 <= 3; T_2 = T_2 + 2)
    {
        for (int J_2 = 1; J_2 <= J2_max; J_2 = J_2 + 2)
        {
            // chan_num++;
            int T2ab_min = 2;
            int T2ab_max = 2;
            if (T_2 == 1)
            {
                T2ab_min = 0;
            }
            int J2ab_min, J2ab_max;
            J2ab_min = std::max(0, J_2 - j2a_max);
            J2ab_max = J_2 + j2a_max;
            for (int T2ab = T2ab_min; T2ab <= T2ab_max; T2ab = T2ab + 2)
            {
                // for (int T_2z = -T_2; T_2z <= T_2; T_2z = T_2z + 2) {
                // cout<<T_2z<<endl;
                if (T2ab == 0)
                {
                    for (int J2ab = J2ab_min; J2ab <= J2ab_max; J2ab = J2ab + 2)
                    {
                        for (int a = a_beg; a <= a_end; a++)
                        {
                            for (int b = b_beg; b <= b_end; b++)
                            {
                                if (Tri(J2ab, sp_t.state[a].j_2, sp_t.state[b].j_2) != 1)
                                    continue;
                                for (int c = c_beg; c <= c_end; c++)
                                {
                                    if (Tri(J2ab, sp_t.state[c].j_2, J_2) != 1)
                                        continue;
                                    /*if (sp_t.state[a].l == 0 && sp_t.state[b].l == 0 && a == b
                                      && b == c && std::abs(T_2z) == 3) continue;*/
                                    state_t.I = -1;
                                    state_t.F = -1;
                                    state_t.Ecut_Flag = -1;
                                    state_t.a = a;
                                    state_t.b = b;
                                    state_t.c = c;
                                    state_t.Jab_2 = J2ab;
                                    state_t.Tab_2 = T2ab;
                                    state_t.J_2 = J_2;
                                    state_t.T_2 = T_2;
                                    state_t.T_2z = 0;
                                    state_t.E = sp_t.state[a].E + sp_t.state[b].E + sp_t.state[c].E;
                                    state_t.Par = this->phase(state_t.E);
                                    state[chan_num].push_back(state_t);
                                }
                            }
                        }
                    }
                }
                else
                {
                    for (int J2ab = J2ab_min; J2ab <= J2ab_max; J2ab = J2ab + 2)
                    {
                        for (int a = a_beg; a <= a_end; a++)
                        {
                            for (int b = a; b <= b_end; b++)
                            {
                                if (Tri(J2ab, sp_t.state[a].j_2, sp_t.state[b].j_2) != 1)
                                    continue;
                                for (int c = c_beg; c <= c_end; c++)
                                {
                                    if (Tri(J2ab, sp_t.state[c].j_2, J_2) != 1)
                                        continue;
                                    /*if (sp_t.state[a].l == 0 && sp_t.state[b].l == 0 && a == b
                                      && b == c && std::abs(T_2z) == 3) continue;*/
                                    state_t.I = -1;
                                    state_t.F = -1;
                                    state_t.Ecut_Flag = -1;
                                    state_t.a = a;
                                    state_t.b = b;
                                    state_t.c = c;
                                    state_t.Jab_2 = J2ab;
                                    state_t.Tab_2 = T2ab;
                                    state_t.J_2 = J_2;
                                    state_t.T_2 = T_2;
                                    state_t.T_2z = 0;
                                    state_t.E = sp_t.state[a].E + sp_t.state[b].E + sp_t.state[c].E;
                                    state_t.Par = this->phase(state_t.E);
                                    state[chan_num].push_back(state_t);
                                }
                            }
                        }
                    }
                }
            }

            /*        for (int J2ab = J2ab_min; J2ab <= J2ab_max; J2ab = J2ab + 2) {
                      for (int a = a_beg; a <= a_end; a++) {
                        // for(int a=0; a<1; a++){
                        // if(sp_t.state[a].E>Emax)continue;
                        for (int b = a; b <= b_end; b++) {
            //szhang            for (int b = b_beg; b <= b_end; b++) {
                          // for(int b=0; b<1; b++){
                          // if(sp_t.state[a].E+sp_t.state[b].E>Emax)continue;
                          if (Tri(J2ab, sp_t.state[a].j_2, sp_t.state[b].j_2) != 1)
                            continue;
                          for (int c = c_beg; c <= c_end; c++) {
            //szhang              for (int c = c_beg; c <= c_end; c++) {
                            // for(int c=0; c<1; c++){
                            // if(sp_t.state[a].E+sp_t.state[b].E+sp_t.state[c].E>Emax)continue;

                            if (Tri(J2ab, sp_t.state[c].j_2, J_2) != 1)
                              continue;
                            /*if (sp_t.state[a].l == 0 && sp_t.state[b].l == 0 && a == b
                              && b == c && std::abs(T_2z) == 3) continue;*/
            /*                state_t.I = -1;
                            state_t.F = -1;
                            state_t.Ecut_Flag = -1;
                            state_t.a = a;
                            state_t.b = b;
                            state_t.c = c;
                            state_t.Jab_2 = J2ab;
                            state_t.Tab_2 = T2ab;
                            state_t.J_2 = J_2;
                            state_t.T_2 = T_2;
                            state_t.T_2z = 0;
                            state_t.E = sp_t.state[a].E + sp_t.state[b].E + sp_t.state[c].E;
                            state_t.Par = this->phase(state_t.E);
                            state[chan_num].push_back(state_t);
                          }
                        }
                        //}
                      }
                    }
                  }*/
            if (state[chan_num].empty())
                chan_num++;
        }
    }

    for (int i = 0; i < chan_size; i++)
    {
        stable_sort(state[i].begin(), state[i].end(),
                    [](State_TP a, State_TP b)
                    {
                        return (1000000 * a.E + 100000 * a.Tab_2 + 10000 * a.Jab_2 + 100 * a.a + a.b + 0.01 * a.c +
                                0.001 * a.T_2z) < (1000000 * b.E + 100000 * b.Tab_2 + 10000 * b.Jab_2 + 100 * b.a +
                                                   b.b + 0.01 * b.c + 0.001 * b.T_2z);
                    });
        int index = 0;
        for (int j = 0; j < state[i].size(); j++)
        {
            state[i][j].index = index;
            index++;
        }
    }
    // cout<<"good--?"<<endl;
    auto it = state.begin();
    while (it != state.end())
    {
        if (it->empty())
        {
            it = state.erase(it);
        }
        else
        {
            it++;
        }
    }
    chan_size = state.size();

    int all_size_T_t = 0;
    for (int i = 0; i < chan_size; i++)
    {
        all_size_T_t += state[i].size();
    }
    this->all_size_T = all_size_T_t;
    /*
      channel.resize(chan_size);

      for (int i = 0; i < chan_size; i++) {
        if (state[i].empty()) {
          channel[i].num = 0;
          channel[i].J_2 = 0;
          channel[i].T_2 = 0;
          channel[i].E_min = 0;
          channel[i].E_max = 0;
          // channel.erase(i);
        } else {
          channel[i].num = state[i].size();
          channel[i].J_2 = state[i][0].J_2;
          channel[i].T_2 = state[i][0].T_2;
          int E_min = state[i][0].E;
          int E_max = state[i][0].E;
          for (int j = 0; j < state[i].size(); j++) {
            if (E_min > state[i][j].E)
              E_min = state[i][j].E;
            if (E_max < state[i][j].E)
              E_max = state[i][j].E;
          }
          channel[i].E_min = E_min;
          channel[i].E_max = E_max;
        }
      }

      // mark the indexE
      for (int i = 0; i < chan_size; i++) {
        int Emin = channel[i].E_min;
        int Emax = channel[i].E_max;
        channel[i].indexE.resize(Emax + 1);
        channel[i].indexE_beg.resize(Emax + 1);
        int flag = 1;
        for (int j = 0; j < state[i].size(); j++) {
          channel[i].indexE[state[i][j].E] = state[i][j].index;
        }
        for (int E = Emin; E <= Emax; E++) {
          int indexE_beg = 0;
          for (int j = 0; j < state[i].size(); j++) {
            if (state[i][j].E == E) {
              indexE_beg = j;
              break;
            }
          }
          channel[i].indexE_beg[E] = indexE_beg;
        }
      }

      // calulate JT2channel
      JT2channel.resize(2); // 0: T=0.5; 1:T=1.5
      for (int i = 0; i <= 1; i++) {
        int T_2 = i * 2 + 1;
        JT2channel[i].resize(J2_max + 1);
        for (int j = 0; j < JT2channel[i].size(); j++)
          JT2channel[i][j] = -1;
        for (int J2 = 1; J2 <= J2_max; J2 = J2 + 2) {
          for (int k = 0; k < channel.size(); k++) {
            if (channel[k].T_2 == T_2 && channel[k].J_2 == J2) {
              JT2channel[i][J2] = k;
              break;
            }
          }
        }
      }

      // Find j2max_sp
      int j2max_sp_t = 1;
      int sp_min = std::min(a_beg, b_beg);
      sp_min = std::min(sp_min, c_beg);

      int sp_max = std::max(a_end, b_end);
      sp_max = std::max(sp_max, c_end);
      for (int i = sp_min; i <= sp_max; i++) {
        int j2 = sp_t.state[i].j_2;
        if (j2 > j2max_sp_t)
          j2max_sp_t = j2;
      }
      this->j2max_sp = j2max_sp_t;
      // Find J2_max
      int J2_max_t = 1;
      for (int i = 0; i < chan_size; i++) {
        if (channel[i].J_2 > J2_max_t)
          J2_max_t = channel[i].J_2;
      }
      this->J2_max_TP = J2_max_t;/**/
}

void TripleP::build_T_standard(SingleP &sp_t, int a_beg, int a_end, int b_beg, int b_end, int c_beg, int c_end)
{
    int Ea = 2 * sp_t.state[a_end].n + sp_t.state[a_end].l;
    int Eb = 2 * sp_t.state[b_end].n + sp_t.state[b_end].l;
    int Ec = 2 * sp_t.state[c_end].n + sp_t.state[c_end].l;
    Emax = Ea + Eb + Ec;
    int j2a_max = sp_t.l_max * 2 + 1;
    J2_max = 3 * j2a_max;
    // int sp_size = sp_t.state.size();
    int chan_size = J2_max + 1;
    state.resize(chan_size);

    State_TP state_t;

    int chan_num = 0;
    for (int T_2 = 1; T_2 <= 3; T_2 = T_2 + 2)
    {
        for (int J_2 = 1; J_2 <= J2_max; J_2 = J_2 + 2)
        {
            // chan_num++;
            int T2ab_min = 2;
            int T2ab_max = 2;
            if (T_2 == 1)
            {
                T2ab_min = 0;
            }
            int J2ab_min, J2ab_max;
            J2ab_min = std::max(0, J_2 - j2a_max);
            J2ab_max = J_2 + j2a_max;
            for (int T2ab = T2ab_min; T2ab <= T2ab_max; T2ab = T2ab + 2)
            {
                // for (int T_2z = -T_2; T_2z <= T_2; T_2z = T_2z + 2) {
                // cout<<T_2z<<endl;
                // 20210404
                if (T2ab == 10)
                {
                    for (int J2ab = J2ab_min; J2ab <= J2ab_max; J2ab = J2ab + 2)
                    {
                        for (int a = a_beg; a <= a_end; a++)
                        {
                            for (int b = b_beg; b <= b_end; b++)
                            {
                                if (Tri(J2ab, sp_t.state[a].j_2, sp_t.state[b].j_2) != 1)
                                    continue;
                                for (int c = c_beg; c <= c_end; c++)
                                {
                                    if (Tri(J2ab, sp_t.state[c].j_2, J_2) != 1)
                                        continue;
                                    /*if (sp_t.state[a].l == 0 && sp_t.state[b].l == 0 && a == b
                                      && b == c && std::abs(T_2z) == 3) continue;*/
                                    state_t.I = -1;
                                    state_t.F = -1;
                                    state_t.Ecut_Flag = -1;
                                    state_t.a = a;
                                    state_t.b = b;
                                    state_t.c = c;
                                    state_t.Jab_2 = J2ab;
                                    state_t.Tab_2 = T2ab;
                                    state_t.J_2 = J_2;
                                    state_t.T_2 = T_2;
                                    state_t.T_2z = 0;
                                    state_t.E = sp_t.state[a].E + sp_t.state[b].E + sp_t.state[c].E;
                                    state_t.Par = this->phase(state_t.E);
                                    state[chan_num].push_back(state_t);
                                }
                            }
                        }
                    }
                }
                else
                {
                    for (int J2ab = J2ab_min; J2ab <= J2ab_max; J2ab = J2ab + 2)
                    {
                        for (int a = a_beg; a <= a_end; a++)
                        {
                            for (int b = b_beg; b <= a; b++)
                            {
                                if (Tri(J2ab, sp_t.state[a].j_2, sp_t.state[b].j_2) != 1)
                                    continue;
                                for (int c = c_beg; c <= b; c++)
                                {
                                    if (Tri(J2ab, sp_t.state[c].j_2, J_2) != 1)
                                        continue;
                                    /*if (sp_t.state[a].l == 0 && sp_t.state[b].l == 0 && a == b
                                      && b == c && std::abs(T_2z) == 3) continue;*/
                                    state_t.I = -1;
                                    state_t.F = -1;
                                    state_t.Ecut_Flag = -1;
                                    state_t.a = a;
                                    state_t.b = b;
                                    state_t.c = c;
                                    state_t.Jab_2 = J2ab;
                                    state_t.Tab_2 = T2ab;
                                    state_t.J_2 = J_2;
                                    state_t.T_2 = T_2;
                                    state_t.T_2z = 0;
                                    state_t.E = sp_t.state[a].E + sp_t.state[b].E + sp_t.state[c].E;
                                    state_t.Par = this->phase(state_t.E);
                                    state[chan_num].push_back(state_t);
                                }
                            }
                        }
                    }
                }
            }

            /*        for (int J2ab = J2ab_min; J2ab <= J2ab_max; J2ab = J2ab + 2) {
                      for (int a = a_beg; a <= a_end; a++) {
                        // for(int a=0; a<1; a++){
                        // if(sp_t.state[a].E>Emax)continue;
                        for (int b = a; b <= b_end; b++) {
            //szhang            for (int b = b_beg; b <= b_end; b++) {
                          // for(int b=0; b<1; b++){
                          // if(sp_t.state[a].E+sp_t.state[b].E>Emax)continue;
                          if (Tri(J2ab, sp_t.state[a].j_2, sp_t.state[b].j_2) != 1)
                            continue;
                          for (int c = c_beg; c <= c_end; c++) {
            //szhang              for (int c = c_beg; c <= c_end; c++) {
                            // for(int c=0; c<1; c++){
                            // if(sp_t.state[a].E+sp_t.state[b].E+sp_t.state[c].E>Emax)continue;

                            if (Tri(J2ab, sp_t.state[c].j_2, J_2) != 1)
                              continue;
                            /*if (sp_t.state[a].l == 0 && sp_t.state[b].l == 0 && a == b
                              && b == c && std::abs(T_2z) == 3) continue;*/
            /*                state_t.I = -1;
                            state_t.F = -1;
                            state_t.Ecut_Flag = -1;
                            state_t.a = a;
                            state_t.b = b;
                            state_t.c = c;
                            state_t.Jab_2 = J2ab;
                            state_t.Tab_2 = T2ab;
                            state_t.J_2 = J_2;
                            state_t.T_2 = T_2;
                            state_t.T_2z = 0;
                            state_t.E = sp_t.state[a].E + sp_t.state[b].E + sp_t.state[c].E;
                            state_t.Par = this->phase(state_t.E);
                            state[chan_num].push_back(state_t);
                          }
                        }
                        //}
                      }
                    }
                  }*/
            if (state[chan_num].empty())
                chan_num++;
        }
    }

    for (int i = 0; i < chan_size; i++)
    {
        stable_sort(state[i].begin(), state[i].end(),
                    [](State_TP a, State_TP b)
                    {
                        return (1000000 * a.E + 100000 * a.Tab_2 + 10000 * a.Jab_2 + 100 * a.a + a.b + 0.01 * a.c +
                                0.001 * a.T_2z) < (1000000 * b.E + 100000 * b.Tab_2 + 10000 * b.Jab_2 + 100 * b.a +
                                                   b.b + 0.01 * b.c + 0.001 * b.T_2z);
                    });
        int index = 0;
        for (int j = 0; j < state[i].size(); j++)
        {
            state[i][j].index = index;
            index++;
        }
    }
    // cout<<"good--?"<<endl;
    auto it = state.begin();
    while (it != state.end())
    {
        if (it->empty())
        {
            it = state.erase(it);
        }
        else
        {
            it++;
        }
    }
    chan_size = state.size();

    int all_size_T_t = 0;
    for (int i = 0; i < chan_size; i++)
    {
        all_size_T_t += state[i].size();
    }
    this->all_size_T = all_size_T_t;
    /*
      channel.resize(chan_size);

      for (int i = 0; i < chan_size; i++) {
        if (state[i].empty()) {
          channel[i].num = 0;
          channel[i].J_2 = 0;
          channel[i].T_2 = 0;
          channel[i].E_min = 0;
          channel[i].E_max = 0;
          // channel.erase(i);
        } else {
          channel[i].num = state[i].size();
          channel[i].J_2 = state[i][0].J_2;
          channel[i].T_2 = state[i][0].T_2;
          int E_min = state[i][0].E;
          int E_max = state[i][0].E;
          for (int j = 0; j < state[i].size(); j++) {
            if (E_min > state[i][j].E)
              E_min = state[i][j].E;
            if (E_max < state[i][j].E)
              E_max = state[i][j].E;
          }
          channel[i].E_min = E_min;
          channel[i].E_max = E_max;
        }
      }

      // mark the indexE
      for (int i = 0; i < chan_size; i++) {
        int Emin = channel[i].E_min;
        int Emax = channel[i].E_max;
        channel[i].indexE.resize(Emax + 1);
        channel[i].indexE_beg.resize(Emax + 1);
        int flag = 1;
        for (int j = 0; j < state[i].size(); j++) {
          channel[i].indexE[state[i][j].E] = state[i][j].index;
        }
        for (int E = Emin; E <= Emax; E++) {
          int indexE_beg = 0;
          for (int j = 0; j < state[i].size(); j++) {
            if (state[i][j].E == E) {
              indexE_beg = j;
              break;
            }
          }
          channel[i].indexE_beg[E] = indexE_beg;
        }
      }

      // calulate JT2channel
      JT2channel.resize(2); // 0: T=0.5; 1:T=1.5
      for (int i = 0; i <= 1; i++) {
        int T_2 = i * 2 + 1;
        JT2channel[i].resize(J2_max + 1);
        for (int j = 0; j < JT2channel[i].size(); j++)
          JT2channel[i][j] = -1;
        for (int J2 = 1; J2 <= J2_max; J2 = J2 + 2) {
          for (int k = 0; k < channel.size(); k++) {
            if (channel[k].T_2 == T_2 && channel[k].J_2 == J2) {
              JT2channel[i][J2] = k;
              break;
            }
          }
        }
      }

      // Find j2max_sp
      int j2max_sp_t = 1;
      int sp_min = std::min(a_beg, b_beg);
      sp_min = std::min(sp_min, c_beg);

      int sp_max = std::max(a_end, b_end);
      sp_max = std::max(sp_max, c_end);
      for (int i = sp_min; i <= sp_max; i++) {
        int j2 = sp_t.state[i].j_2;
        if (j2 > j2max_sp_t)
          j2max_sp_t = j2;
      }
      this->j2max_sp = j2max_sp_t;
      // Find J2_max
      int J2_max_t = 1;
      for (int i = 0; i < chan_size; i++) {
        if (channel[i].J_2 > J2_max_t)
          J2_max_t = channel[i].J_2;
      }
      this->J2_max_TP = J2_max_t;/**/
}

void TripleP::build_TTz(SingleP &sp_t, int a_beg, int a_end, int b_beg, int b_end, int c_beg, int c_end)
{
    int Ea = 2 * sp_t.state[a_end].n + sp_t.state[a_end].l;
    int Eb = 2 * sp_t.state[b_end].n + sp_t.state[b_end].l;
    int Ec = 2 * sp_t.state[c_end].n + sp_t.state[c_end].l;
    Emax = Ea + Eb + Ec;
    int j2a_max = sp_t.l_max * 2 + 1;
    J2_max = 3 * j2a_max;
    // int sp_size = sp_t.state.size();
    int chan_size = J2_max + 1;
    state.resize(chan_size);

    State_TP state_t;
    int chan_num = 0;
    for (int T_2 = 1; T_2 <= 3; T_2 = T_2 + 2)
    {
        for (int J_2 = 1; J_2 <= J2_max; J_2 = J_2 + 2)
        {
            // chan_num++;
            int T2ab_min = 2;
            int T2ab_max = 2;
            if (T_2 == 1)
            {
                T2ab_min = 0;
            }
            int J2ab_min, J2ab_max;
            J2ab_min = std::max(0, J_2 - j2a_max);
            J2ab_max = J_2 + j2a_max;
            for (int T2ab = T2ab_min; T2ab <= T2ab_max; T2ab = T2ab + 2)
            {
                for (int T_2z = -T_2; T_2z <= T_2; T_2z = T_2z + 2)
                {
                    // cout<<T_2z<<endl;
                    for (int J2ab = J2ab_min; J2ab <= J2ab_max; J2ab = J2ab + 2)
                    {
                        for (int a = a_beg; a <= a_end; a++)
                        {
                            // for(int a=0; a<1; a++){
                            // if(sp_t.state[a].E>Emax)continue;
                            for (int b = b_beg; b <= b_end; b++)
                            {
                                // for(int b=0; b<1; b++){
                                // if(sp_t.state[a].E+sp_t.state[b].E>Emax)continue;
                                if (Tri(J2ab, sp_t.state[a].j_2, sp_t.state[b].j_2) != 1)
                                    continue;
                                for (int c = c_beg; c <= c_end; c++)
                                {
                                    // for(int c=0; c<1; c++){
                                    // if(sp_t.state[a].E+sp_t.state[b].E+sp_t.state[c].E>Emax)continue;

                                    if (Tri(J2ab, sp_t.state[c].j_2, J_2) != 1)
                                        continue;
                                    if (sp_t.state[a].l == 0 && sp_t.state[b].l == 0 && a == b && b == c &&
                                        std::abs(T_2z) == 3)
                                        continue;
                                    state_t.a = a;
                                    state_t.b = b;
                                    state_t.c = c;
                                    state_t.Jab_2 = J2ab;
                                    state_t.Tab_2 = T2ab;
                                    state_t.J_2 = J_2;
                                    state_t.T_2 = T_2;
                                    state_t.T_2z = T_2z;
                                    state_t.E = sp_t.state[a].E + sp_t.state[b].E + sp_t.state[c].E;
                                    state_t.Par = this->phase(state_t.E);
                                    state[chan_num].push_back(state_t);
                                }
                            }
                        }
                    }
                }
            }
            if (state[chan_num].empty())
                chan_num++;
        }
    }

    for (int i = 0; i < chan_size; i++)
    {
        stable_sort(state[i].begin(), state[i].end(),
                    [](State_TP a, State_TP b)
                    {
                        return (1000000 * a.E + 100000 * a.Tab_2 + 10000 * a.Jab_2 + 100 * a.a + a.b + 0.01 * a.c +
                                0.001 * a.T_2z) < (1000000 * b.E + 100000 * b.Tab_2 + 10000 * b.Jab_2 + 100 * b.a +
                                                   b.b + 0.01 * b.c + 0.001 * b.T_2z);
                    });
        int index = 0;
        for (int j = 0; j < state[i].size(); j++)
        {
            state[i][j].index = index;
            index++;
        }
    }
    // cout<<"good--?"<<endl;
    auto it = state.begin();
    while (it != state.end())
    {
        if (it->empty())
        {
            it = state.erase(it);
        }
        else
        {
            it++;
        }
    }
    chan_size = state.size();

    channel.resize(chan_size);

    for (int i = 0; i < chan_size; i++)
    {
        if (state[i].empty())
        {
            channel[i].num = 0;
            channel[i].J_2 = 0;
            channel[i].T_2 = 0;
            channel[i].E_min = 0;
            channel[i].E_max = 0;
            // channel.erase(i);
        }
        else
        {
            channel[i].num = state[i].size();
            channel[i].J_2 = state[i][0].J_2;
            channel[i].T_2 = state[i][0].T_2;
            int E_min = state[i][0].E;
            int E_max = state[i][0].E;
            for (int j = 0; j < state[i].size(); j++)
            {
                if (E_min > state[i][j].E)
                    E_min = state[i][j].E;
                if (E_max < state[i][j].E)
                    E_max = state[i][j].E;
            }
            channel[i].E_min = E_min;
            channel[i].E_max = E_max;
        }
    }

    // mark the indexE
    for (int i = 0; i < chan_size; i++)
    {
        int Emin = channel[i].E_min;
        int Emax = channel[i].E_max;
        channel[i].indexE.resize(Emax + 1);
        channel[i].indexE_beg.resize(Emax + 1);
        int flag = 1;
        for (int j = 0; j < state[i].size(); j++)
        {
            channel[i].indexE[state[i][j].E] = state[i][j].index;
        }
        for (int E = Emin; E <= Emax; E++)
        {
            int indexE_beg = 0;
            for (int j = 0; j < state[i].size(); j++)
            {
                if (state[i][j].E == E)
                {
                    indexE_beg = j;
                    break;
                }
            }
            channel[i].indexE_beg[E] = indexE_beg;
        }
    }

    // calulate JT2channel
    JT2channel.resize(2); // 0: T=0.5; 1:T=1.5
    for (int i = 0; i <= 1; i++)
    {
        int T_2 = i * 2 + 1;
        JT2channel[i].resize(J2_max + 1);
        for (int j = 0; j < JT2channel[i].size(); j++)
            JT2channel[i][j] = -1;
        for (int J2 = 1; J2 <= J2_max; J2 = J2 + 2)
        {
            for (int k = 0; k < channel.size(); k++)
            {
                if (channel[k].T_2 == T_2 && channel[k].J_2 == J2)
                {
                    JT2channel[i][J2] = k;
                    break;
                }
            }
        }
    }

    // Find j2max_sp
    int j2max_sp_t = 1;
    int sp_min = std::min(a_beg, b_beg);
    sp_min = std::min(sp_min, c_beg);

    int sp_max = std::max(a_end, b_end);
    sp_max = std::max(sp_max, c_end);
    for (int i = sp_min; i <= sp_max; i++)
    {
        int j2 = sp_t.state[i].j_2;
        if (j2 > j2max_sp_t)
            j2max_sp_t = j2;
    }
    this->j2max_sp = j2max_sp_t;
}
void TripleP::Delet_Sort_T()
{
    // call Select_FI_T first !!!
    // 1. Delete by .F = -1 && .I = -1
    // 2. Sort for index and channel
    //
    // Delete
    vector<vector<State_TP>> state_t;
    state_t = this->state;
    int chan_size = state_t.size();
    state.clear();
    state.resize(chan_size);

    for (int ch = 0; ch < chan_size; ch++)
    {
        int num_I = 0;
        int num_F = 0;
        for (int i = 0; i < state_t[ch].size(); i++)
        {
            if (state_t[ch][i].F > 0)
                num_F++;
            if (state_t[ch][i].I > 0)
                num_I++;
        }
        if (num_F > 0 && num_I > 0)
        {
            for (int i = 0; i < state_t[ch].size(); i++)
            {
                if (state_t[ch][i].F < 0 && state_t[ch][i].I < 0)
                    continue;
                state[ch].push_back(state_t[ch][i]);
            }
        }
    }
    //
    // Sort
    // cout << "Good ? at TripleP::Delet_Sort_T" << endl;
    this->sort();
    // cout << "Good 2? at TripleP::Delet_Sort_T" << endl;
}
void TripleP::Delet_conf_T(SingleP &sp_t, vector<vector<int>> Sign, vector<int> E_cut_gather,
                           vector<int> Same_Particles_gather)
{
    // cout << "Start TripleP::Delet_conf_T " << endl;
    //
    // Delete
    int file_num = Sign.size();
    int size_ch = state.size();
    // this->E_cut_conf = E_cut;
    int TPconf_size = 0;

    // cout << "k = " << k << "\t E_cut_gather: " << E_cut_gather[k] << endl;
    for (int ch = 0; ch < size_ch; ch++)
    {
        int size = state[ch].size();
        for (int f = 0; f < size; f++)
        {
            if (state[ch][f].F < 0)
                continue;
            int ap = state[ch][f].a;
            int bp = state[ch][f].b;
            int cp = state[ch][f].c;
            int E_ap = sp_t.state[ap].E;
            int E_bp = sp_t.state[bp].E;
            int E_cp = sp_t.state[cp].E;
            for (int i = 0; i < state[ch].size(); i++)
            {
                if (state[ch][i].I < 0)
                    continue;
                int a = state[ch][i].a;
                int b = state[ch][i].b;
                int c = state[ch][i].c;
                int E_a = sp_t.state[a].E;
                int E_b = sp_t.state[b].E;
                int E_c = sp_t.state[c].E;
                int Etot;
                int flag = -1;

                int flag_2 = -1;
                for (int k = 0; k < file_num; k++)
                {
                    switch (Same_Particles_gather[k])
                    {
                        case -1: flag_2 = 1; break;
                        case 1:
                            if (ap == a)
                                flag_2 = 1;
                            break;
                        case 2:
                            if (bp == b)
                                flag_2 = 1;
                            break;
                        case 3:
                            if (cp == c)
                                flag_2 = 1;
                            break;
                        case 12:
                            if (ap == a && bp == b)
                                flag_2 = 1;
                            break;
                        case 13:
                            if (ap == a && cp == c)
                                flag_2 = 1;
                            break;
                        case 23:
                            if (bp == b && cp == c)
                                flag_2 = 1;
                            break;
                        case 123:
                            if (ap == a && bp == b && cp == c)
                                flag_2 = 1;
                            break;
                        case -2:
                            if (ap > a || (ap == a && bp > b) || (ap == a && bp == b && cp >= c))
                                flag_2 = 1;
                            break;
                        default:
                            cout << "Wrong happened here @ TripleP::build_conf_T "
                                    "Same_Particles_gather[k] = "
                                 << k << "\t" << Same_Particles_gather[k] << endl;
                            exit(0);
                    }
                    if (flag_2 < 0)
                        continue;
                    if (this->FI_compare(state[ch][f].F, state[ch][i].I, k) < 0)
                        continue;
                    Etot = E_ap * Sign[k][0] + E_bp * Sign[k][1] + E_cp * Sign[k][2];
                    Etot += E_a * Sign[k][3] + E_b * Sign[k][4] + E_c * Sign[k][5];
                    if (std::abs(Etot) <= E_cut_gather[k])
                    {
                        flag = 1;
                    }
                }

                if (flag > 0)
                {
                    state[ch][i].Ecut_Flag = 1;
                    state[ch][f].Ecut_Flag = 1;
                }
            }
        }
    }

    vector<vector<State_TP>> state_t;
    state_t = this->state;
    int chan_size = state_t.size();
    state.clear();
    state.resize(chan_size);

    for (int ch = 0; ch < chan_size; ch++)
    {
        for (int i = 0; i < state_t[ch].size(); i++)
        {
            if (state_t[ch][i].Ecut_Flag != 1)
                continue;
            state[ch].push_back(state_t[ch][i]);
        }
    }

    auto it = state.begin();
    while (it != state.end())
    {
        if (it->empty())
        {
            it = state.erase(it);
        }
        else
        {
            it++;
        }
    }
    this->sort();
}
void TripleP::Delet_Sort_Tz()
{
    // call Select_FI_T first !!!
    // 1. Delete by .F = -1 && .I = -1
    // 2. Sort for index and channel
    //
    // Delete
    vector<vector<State_TP>> state_Tz_t;
    state_Tz_t = this->state_Tz;
    int chan_size = state_Tz_t.size();
    state_Tz.clear();
    state_Tz.resize(chan_size);

    for (int ch = 0; ch < chan_size; ch++)
    {
        int num_I = 0;
        int num_F = 0;
        for (int i = 0; i < state_Tz_t[ch].size(); i++)
        {
            if (state_Tz_t[ch][i].F > 0)
                num_F++;
            if (state_Tz_t[ch][i].I > 0)
                num_I++;
        }
        if (num_F > 0 && num_I > 0)
        {
            for (int i = 0; i < state_Tz_t[ch].size(); i++)
            {
                if (state_Tz_t[ch][i].F < 0 && state_Tz_t[ch][i].I < 0)
                    continue;
                state_Tz[ch].push_back(state_Tz_t[ch][i]);
            }
        }
    }
    this->sort_Tz();
}
void TripleP::Delet_conf_Tz(SingleP &sp_t, vector<vector<int>> Sign, vector<int> E_cut_gather,
                            vector<int> Same_Particles_gather)
{
    // cout << "Start TripleP::Delet_conf_Tz " << endl;

    // call build_conf_T first !!!
    // 1. Delete by .E < TPconf_E[ch].E_I && TPconf_E[ch].E_I
    // 2. Sort for index and channel
    //
    // Delete
    int file_num = Sign.size();
    int ch_num = state_Tz.size();
    /*cout << "Start TripleP::build_conf_Tz_S file_num : " << file_num
         << "\t ch_num :" << ch_num << endl;/**/

    int TPconf_size = 0;

    for (int ch = 0; ch < ch_num; ch++)
    {
        int size = state_Tz[ch].size();
        for (int f = 0; f < size; f++)
        {
            if (state_Tz[ch][f].F < 0)
                continue;
            int ap = state_Tz[ch][f].a;
            int bp = state_Tz[ch][f].b;
            int cp = state_Tz[ch][f].c;
            int E_ap = sp_t.state_Tz[ap].E;
            int E_bp = sp_t.state_Tz[bp].E;
            int E_cp = sp_t.state_Tz[cp].E;
            for (int i = 0; i < size; i++)
            {
                if (state_Tz[ch][i].I < 0)
                    continue;
                int a = state_Tz[ch][i].a;
                int b = state_Tz[ch][i].b;
                int c = state_Tz[ch][i].c;
                int E_a = sp_t.state_Tz[a].E;
                int E_b = sp_t.state_Tz[b].E;
                int E_c = sp_t.state_Tz[c].E;

                int flag = -1;
                for (int k = 0; k < file_num; k++)
                {
                    int flag_2 = -1;
                    switch (Same_Particles_gather[k])
                    {
                        case -1: flag_2 = 1; break;
                        case 1:
                            if (ap == a)
                                flag_2 = 1;
                            break;
                        case 2:
                            if (bp == b)
                                flag_2 = 1;
                            break;
                        case 3:
                            if (cp == c)
                                flag_2 = 1;
                            break;
                        case 12:
                            if (ap == a && bp == b)
                                flag_2 = 1;
                            break;
                        case 13:
                            if (ap == a && cp == c)
                                flag_2 = 1;
                            break;
                        case 23:
                            if (bp == b && cp == c)
                                flag_2 = 1;
                            break;
                        case 123:
                            if (ap == a && bp == b && cp == c)
                                flag_2 = 1;
                            break;
                        case -2: flag_2 = 1; break;
                        default:
                            cout << "Wrong happened here @ TripleP::build_conf_Tz "
                                    "Same_Particles_gather[k] = "
                                 << k << "\t" << Same_Particles_gather[k] << endl;
                            exit(0);
                    }
                    if (flag_2 < 0)
                        continue;
                    if (this->FI_compare(state_Tz[ch][f].F, state_Tz[ch][i].I, k) < 0)
                        continue;
                    int Etot = E_ap * Sign[k][0] + E_bp * Sign[k][1] + E_cp * Sign[k][2];
                    Etot += E_a * Sign[k][3] + E_b * Sign[k][4] + E_c * Sign[k][5];

                    if (std::abs(Etot) <= E_cut_gather[k])
                    {
                        flag = 1;
                    }
                }
                if (flag > 0)
                {
                    state_Tz[ch][i].Ecut_Flag = 1;
                    state_Tz[ch][f].Ecut_Flag = 1;
                }
            }
        }
    }

    vector<vector<State_TP>> state_Tz_t;
    state_Tz_t = this->state_Tz;
    int chan_size = state_Tz.size();
    state_Tz.clear();
    state_Tz.resize(chan_size);
    // cout << "?? good chan_size = " << chan_size << endl;
    for (int ch = 0; ch < chan_size; ch++)
    {
        int E_FI_max = 0;

        for (int i = 0; i < state_Tz_t[ch].size(); i++)
        {
            if (state_Tz_t[ch][i].Ecut_Flag != 1)
                continue;
            state_Tz[ch].push_back(state_Tz_t[ch][i]);
        }
    }
    auto it = state_Tz.begin();
    while (it != state_Tz.end())
    {
        if (it->empty())
        {
            it = state_Tz.erase(it);
        }
        else
        {
            it++;
        }
    }
    // cout << "?? good " << endl;
    this->sort_Tz();
}
void TripleP::Select_FI_T(SingleP &sp_t, vector<vector<vector<int>>> allow_FI_gather)
{
    // orbits which particles can run :
    //  min: allow_FI[0][a', b', c', a, b, c]
    //  max: allow_FI[1][a', b', c', a, b, c]
    int file_num = allow_FI_gather.size();
    int sp_min_t = 100;
    int sp_max_t = -1;

    int Flag = 0;
    for (int k = 0; k < file_num; k++)
    {
        Flag = std::pow(10, k);

        vector<vector<int>> allow_FI;
        allow_FI = allow_FI_gather[k];
        // cout << "\ta'\t b'\t c'\t a\t b\t c\t" << endl;
        /*for (int i = 0; i < 2; i++) {
          if (i == 0)
            cout << "min: \t";
          if (i == 1)
            cout << "max: \t";
          for (int j = 0; j < 6; j++) {
            cout << allow_FI[i][j] << "\t";
            if (allow_FI[i][j] > sp_max_t)
              sp_max_t = allow_FI[i][j];
            if (allow_FI[i][j] < sp_min_t)
              sp_min_t = allow_FI[i][j];
          }
          cout << endl;
        }/**/

        int ap_min = allow_FI[0][0];
        int bp_min = allow_FI[0][1];
        int cp_min = allow_FI[0][2];
        int a_min = allow_FI[0][3];
        int b_min = allow_FI[0][4];
        int c_min = allow_FI[0][5];

        int ap_max = allow_FI[1][0];
        int bp_max = allow_FI[1][1];
        int cp_max = allow_FI[1][2];
        int a_max = allow_FI[1][3];
        int b_max = allow_FI[1][4];
        int c_max = allow_FI[1][5];

        for (int ch = 0; ch < state.size(); ch++)
        {
            for (int i = 0; i < state[ch].size(); i++)
            {
                int a = state[ch][i].a;
                int b = state[ch][i].b;
                int c = state[ch][i].c;
                if (a < ap_min || a > ap_max || b < bp_min || b > bp_max || c < cp_min || c > cp_max)
                {
                    int unuse;
                }
                else
                {
                    if (state[ch][i].F < 0)
                    {
                        state[ch][i].F = Flag;
                    }
                    else
                    {
                        state[ch][i].F += Flag;
                    }
                }
                if (a < a_min || a > a_max || b < b_min || b > b_max || c < c_min || c > c_max)
                {
                    int unuse;
                }
                else
                {
                    if (state[ch][i].I < 0)
                    {
                        state[ch][i].I = Flag;
                    }
                    else
                    {
                        state[ch][i].I += Flag;
                    }
                }
            }
        }
    }
    // Find j2max_sp
    int j2max_sp_t = 1;
    int sp_min = sp_min_t;
    int sp_max = sp_max_t;
    // szhang 2021/2/18
    for (int i = sp_min; i <= sp_max; i++)
    {
        int j2 = sp_t.state[i].j_2;
        if (j2 > j2max_sp_t)
            j2max_sp_t = j2;
    }
    this->j2max_sp = j2max_sp_t;
}

void DoubleP::Select_FI_Tz_Luigi(SingleP &sp_t, int E_cut, int E_modle_SP)
{
    // orbits which particles can run :

    for (int ch = 0; ch < state_Tz.size(); ch++)
    {
        // int T2z = channel_Tz[ch].T_2z;
        for (int i = 0; i < state_Tz[ch].size(); i++)
        {
            int a = state_Tz[ch][i].a;
            int b = state_Tz[ch][i].b;
            // int tz_a = sp_t.state_Tz[a].tz_2;
            int E_dp = sp_t.state_Tz[a].E + sp_t.state_Tz[b].E;
            // if (T2z == 0 && tz_a < 0)
            //   continue;
            if (std::abs(E_dp - 2 * E_modle_SP) <= E_cut)
            {
                state_Tz[ch][i].I = 1;
                state_Tz[ch][i].F = 1;
            }
        }
    }
}

void TripleP::Select_FI_Tz(vector<vector<vector<int>>> allow_FI_gather)
{
    // orbits which particles can run :
    //  min: allow_FI[0][a', b', c', a, b, c]
    //  max: allow_FI[1][a, b, c, a, b, c]
    int file_num = allow_FI_gather.size();
    int Flag = 0;
    for (int k = 0; k < file_num; k++)
    {
        Flag = std::pow(10, k);
        vector<vector<int>> allow_FI;
        allow_FI = allow_FI_gather[k];
        int ap_min = allow_FI[0][0] * 2;
        int bp_min = allow_FI[0][1] * 2;
        int cp_min = allow_FI[0][2] * 2;
        int a_min = allow_FI[0][3] * 2;
        int b_min = allow_FI[0][4] * 2;
        int c_min = allow_FI[0][5] * 2;

        int ap_max = allow_FI[1][0] * 2 + 1;
        int bp_max = allow_FI[1][1] * 2 + 1;
        int cp_max = allow_FI[1][2] * 2 + 1;
        int a_max = allow_FI[1][3] * 2 + 1;
        int b_max = allow_FI[1][4] * 2 + 1;
        int c_max = allow_FI[1][5] * 2 + 1;

        for (int ch = 0; ch < state_Tz.size(); ch++)
        {
            for (int i = 0; i < state_Tz[ch].size(); i++)
            {
                int a = state_Tz[ch][i].a;
                int b = state_Tz[ch][i].b;
                int c = state_Tz[ch][i].c;
                if (a < ap_min || a > ap_max || b < bp_min || b > bp_max || c < cp_min || c > cp_max)
                {
                    int unuse;
                }
                else
                {
                    if (state_Tz[ch][i].F < 0)
                    {
                        state_Tz[ch][i].F = Flag;
                    }
                    else
                    {
                        state_Tz[ch][i].F += Flag;
                    }
                }
                if (a < a_min || a > a_max || b < b_min || b > b_max || c < c_min || c > c_max)
                {
                    int unuse;
                }
                else
                {
                    if (state_Tz[ch][i].I < 0)
                    {
                        state_Tz[ch][i].I = Flag;
                    }
                    else
                    {
                        state_Tz[ch][i].I += Flag;
                    }
                }
            }
        }
    }
}

int TripleP::FI_compare(int F, int I, int k)
{
    // return 0: different; n>0 : allowed configure n times
    int n = -1;
    std::string F_s = std::to_string(F);
    std::string I_s = std::to_string(I);
    int size_F = F_s.size();
    int size_I = I_s.size();
    int size = std::min(size_F, size_I);
    if (k >= size)
        return n;
    /*if (k >= size) {
      cout << "Wrong happend at TripleP::FI_compare" << endl;
      cout << "F_s : " << F_s << "\t I_s : " << I_s << endl;
      cout << "F_s.length() = " << F_s.length() << "\t size = " << size
           << "\t k = " << k << endl;
      exit(0);
    }/**/
    int k_I = size_I - 1 - k;
    int k_F = size_F - 1 - k;
    char I_c = I_s[k_I];
    if ((F_s[k_F] == I_s[k_I]) && I_c != '0')
    {
        n = 1;
        // cout<<endl;
        // cout<<"k_F : "<<k_F<<"\t F_s : "<<F_s[k_F]<<"\t k_I:"<<k_I<<"\t
        // I_s[k_I]:"<<I_s[k_I]<<endl;
    }

    /*if ( size > 1 && n ==-1)
      cout << "F_s : " << F_s << "\t I_s : " << I_s << "k : " << k
           << "\t n= " << n << endl;/**/
    return n;
}

int TripleP::FI_compare(int F, int I)
{
    // return 0: different; n>0 : allowed configure n times
    int n = -1;
    std::string F_s = std::to_string(F);
    std::string I_s = std::to_string(I);
    int size_F = F_s.size();
    int size_I = I_s.size();
    int size = std::min(size_F, size_I);

    /*if (k >= size) {
      cout << "Wrong happend at TripleP::FI_compare" << endl;
      cout << "F_s : " << F_s << "\t I_s : " << I_s << endl;
      cout << "F_s.length() = " << F_s.length() << "\t size = " << size
           << "\t k = " << k << endl;
      exit(0);
    }/**/
    for (int k = 0; k < size; k++)
    {
        int k_I = size_I - 1 - k;
        int k_F = size_F - 1 - k;
        char I_c = I_s[k_I];
        if ((F_s[k_F] == I_s[k_I]) && I_c != '0')
        {
            n = 1;
            break;
            // cout<<endl;
            // cout<<"k_F : "<<k_F<<"\t F_s : "<<F_s[k_F]<<"\t k_I:"<<k_I<<"\t
            // I_s[k_I]:"<<I_s[k_I]<<endl;
        }
    }

    /*if ( size > 1 && n ==-1)
      cout << "F_s : " << F_s << "\t I_s : " << I_s << "k : " << k
           << "\t n= " << n << endl;/**/
    return n;
}

void TripleP::build_conf_T(SingleP &sp_t, vector<vector<int>> Sign, vector<int> E_cut_gather,
                           vector<int> Same_Particles_gather)
{
    // build TPconf
    // | E_{omega} + E_{hole} - E_{particle} | < Ecut
    // E_Sign [a', b', c', a, b, c] = -1 {particle} +1 {omega or hole}
    /*int s_ap = E_Sign[0];
    int s_bp = E_Sign[1];
    int s_cp = E_Sign[2];
    int s_a = E_Sign[3];
    int s_b = E_Sign[4];
    int s_c = E_Sign[5];*/

    /*int A_t = 11;
    int B_t = 1001;
    cout<<"A_t : "<<A_t<<"\t B_t"<<B_t<<endl;
    for (int k = 0; k < 4; k++) {
      cout<<"\t\t \t k ="<<k<<"\t compare : "<<this->FI_compare(A_t, B_t,
    k)<<endl;
    }
    //exit(0);/**/
    int file_num = Sign.size();

    TPconf.resize(state.size());
    TPconf_k.resize(file_num);
    // this->E_cut_conf = E_cut;
    int TPconf_size = 0;
    for (int k = 0; k < file_num; k++)
    {
        TPconf_k[k].resize(state.size());
        // cout << "k = " << k << "\t E_cut_gather: " << E_cut_gather[k] << endl;
        for (int ch = 0; ch < state.size(); ch++)
        {
            for (int f = 0; f < state[ch].size(); f++)
            {
                if (state[ch][f].F < 0)
                    continue;
                int ap = state[ch][f].a;
                int bp = state[ch][f].b;
                int cp = state[ch][f].c;
                int E_ap = sp_t.state[ap].E;
                int E_bp = sp_t.state[bp].E;
                int E_cp = sp_t.state[cp].E;
                for (int i = 0; i < state[ch].size(); i++)
                {
                    if (state[ch][i].I < 0)
                        continue;
                    int a = state[ch][i].a;
                    int b = state[ch][i].b;
                    int c = state[ch][i].c;
                    int E_a = sp_t.state[a].E;
                    int E_b = sp_t.state[b].E;
                    int E_c = sp_t.state[c].E;
                    int Etot;
                    int flag = -1;

                    int flag_2 = -1;
                    switch (Same_Particles_gather[k])
                    {
                        case -1: flag_2 = 1; break;
                        case 1:
                            if (ap == a)
                                flag_2 = 1;
                            break;
                        case 2:
                            if (bp == b)
                                flag_2 = 1;
                            break;
                        case 3:
                            if (cp == c)
                                flag_2 = 1;
                            break;
                        case 12:
                            if (ap == a && bp == b)
                                flag_2 = 1;
                            break;
                        case 13:
                            if (ap == a && cp == c)
                                flag_2 = 1;
                            break;
                        case 23:
                            if (bp == b && cp == c)
                                flag_2 = 1;
                            break;
                        case 123:
                            if (ap == a && bp == b && cp == c)
                                flag_2 = 1;
                            break;
                        case -2:
                            if (ap > a || (ap == a && bp > b) || (ap == a && bp == b && cp >= c))
                                flag_2 = 1;
                            break;
                        default:
                            cout << "Wrong happened here @ TripleP::build_conf_T "
                                    "Same_Particles_gather[k] = "
                                 << k << "\t" << Same_Particles_gather[k] << endl;
                            exit(0);
                    }
                    if (flag_2 < 0)
                        continue;

                    if (this->FI_compare(state[ch][f].F, state[ch][i].I, k) < 0)
                        continue;
                    Etot = E_ap * Sign[k][0] + E_bp * Sign[k][1] + E_cp * Sign[k][2];
                    Etot += E_a * Sign[k][3] + E_b * Sign[k][4] + E_c * Sign[k][5];
                    if (std::abs(Etot) <= E_cut_gather[k])
                    {
                        flag = 1;
                    }

                    if (flag > 0)
                    {
                        state[ch][i].Ecut_Flag = 1;
                        state[ch][f].Ecut_Flag = 1;
                        State_Conf conf_t;
                        conf_t.F = f;
                        conf_t.I = i;
                        conf_t.E_ex = -1;
                        TPconf[ch].push_back(conf_t);
                        TPconf_k[k][ch].push_back(conf_t);
                        TPconf_size++;
                    }
                }
            }
        }
    }
    /*
    std::ofstream file;
    file.open("data/TPconf.dat");
    file << "Total size is : " << TPconf_size << endl;
    file << "File num : " << TPconf_k.size() << endl;
    for (int k = 0; k < TPconf_k.size(); k++) {
      file << "\t === file No. " << k << " ===" << endl;
      for (int ch = 0; ch < TPconf_k[k].size(); ch++) {
        file << "\t \t ch : " << ch << "\t size : " << TPconf_k[k][ch].size()
             << endl;
      }
    }
    for (int ch = 0; ch < TPconf.size(); ch++) {
      file << "\t == channel : " << ch << "\t == " << endl;
      for (int i = 0; i < TPconf[ch].size(); i++) {
        file << i << "\t" << TPconf[ch][i].F << "\t" << TPconf[ch][i].I << endl;
      }
    }
    file.close();/**/

    // &  build TPconf_E
    TPconf_E.resize(file_num);
    for (int k = 0; k < file_num; k++)
    {
        TPconf_E[k].resize(state.size());
        for (int ch = 0; ch < state.size(); ch++)
        {
            if (TPconf_k[k][ch].empty())
                continue;

            for (int i = 0; i < TPconf_k[k][ch].size(); i++)
            {
                int F = TPconf_k[k][ch][i].F;
                int I = TPconf_k[k][ch][i].I;
                if (this->FI_compare(state[ch][F].F, state[ch][I].I, k) < 0)
                    continue;
                int E_f = state[ch][F].E;
                int E_i = state[ch][I].E;
                State_TPconf_E TPconf_E_t;
                TPconf_E_t.E_F = E_f;
                TPconf_E_t.E_I = E_i;
                if (i == 0)
                    TPconf_E[k][ch].push_back(TPconf_E_t);
                int flag = 1;
                for (int j = 0; j < TPconf_E[k][ch].size(); j++)
                {
                    if (TPconf_E_t == TPconf_E[k][ch][j])
                    {
                        flag = 0;
                        break;
                    }
                }
                if (flag == 1)
                    TPconf_E[k][ch].push_back(TPconf_E_t);
            }
        }
    }

    /*file.open("data/TPconf_E.dat");
    file << "TPconf_E : " << endl;
    for (int k = 0; k < file_num; k++) {
      for (int ch = 0; ch < TPconf_E[k].size(); ch++) {
        file << "\t ---- File_num : " << k << " ----- ";
        file << "\t == channel : " << ch << "\t == " << endl;
        for (int i = 0; i < TPconf_E[k][ch].size(); i++) {
          file << i << "\t" << TPconf_E[k][ch][i].E_F << "\t"
               << TPconf_E[k][ch][i].E_I << endl;
        }
      }
    }
    file.close();/**/
    // &  build TPconf_E_tot
    TPconf_E_tot.resize(file_num);
    for (int k = 0; k < file_num; k++)
    {
        for (int ch = 0; ch < state.size(); ch++)
        {
            if (TPconf_E[k][ch].empty())
                continue;
            if (TPconf_E_tot[k].empty())
            {
                TPconf_E_tot[k].push_back(TPconf_E[k][ch][0]);
            }
            for (int i = 0; i < TPconf_E[k][ch].size(); i++)
            {
                int flag = 1;
                for (int j = 0; j < TPconf_E_tot[k].size(); j++)
                {
                    if (TPconf_E[k][ch][i] == TPconf_E_tot[k][j])
                    {
                        flag = 0;
                        break;
                    }
                }
                if (flag == 1)
                    TPconf_E_tot[k].push_back(TPconf_E[k][ch][i]);
            }
        }
    }
    /*file.open("data/TPconf_E_tot.dat");
    file << "TPconf_E_tot : " << endl;
    for (int k = 0; k < file_num; k++) {
      file << "\t ---- File_num : " << k << " ----- " << endl;
      for (int i = 0; i < TPconf_E_tot[k].size(); i++) {
        file << i << "\t" << TPconf_E_tot[k][i].E_F << "\t"
             << TPconf_E_tot[k][i].E_I << endl;
      }
    }
    file.close();/**/
}

void TripleP::build_conf_T_S(SingleP &sp_t, vector<vector<int>> Sign, vector<int> E_cut_gather,
                             vector<int> Same_Particles_gather)
{
    // build TPconf
    // | E_{omega} + E_{hole} - E_{particle} | < Ecut
    // E_Sign [a', b', c', a, b, c] = -1 {particle} +1 {omega or hole}
    /*int s_ap = E_Sign[0];
    int s_bp = E_Sign[1];
    int s_cp = E_Sign[2];
    int s_a = E_Sign[3];
    int s_b = E_Sign[4];
    int s_c = E_Sign[5];*/

    int file_num = Sign.size();
    int size_ch = state.size();
    TPconf_S.cal_init(size_ch, 0);
    // this->E_cut_conf = E_cut;
    int TPconf_size = 0;

    // cout << "k = " << k << "\t E_cut_gather: " << E_cut_gather[k] << endl;
    for (int ch = 0; ch < size_ch; ch++)
    {
        int size = state[ch].size();
        TPconf_S.cal_beg(size, size);
        for (int f = 0; f < size; f++)
        {
            TPconf_S.cal_row_off(ch, f);
            if (state[ch][f].F < 0)
                continue;
            int ap = state[ch][f].a;
            int bp = state[ch][f].b;
            int cp = state[ch][f].c;
            int E_ap = sp_t.state[ap].E;
            int E_bp = sp_t.state[bp].E;
            int E_cp = sp_t.state[cp].E;
            for (int i = 0; i < state[ch].size(); i++)
            {
                if (state[ch][i].I < 0)
                    continue;
                int a = state[ch][i].a;
                int b = state[ch][i].b;
                int c = state[ch][i].c;
                int E_a = sp_t.state[a].E;
                int E_b = sp_t.state[b].E;
                int E_c = sp_t.state[c].E;
                int Etot;
                int flag = -1;

                int flag_2 = -1;
                for (int k = 0; k < file_num; k++)
                {
                    switch (Same_Particles_gather[k])
                    {
                        case -1: flag_2 = 1; break;
                        case 1:
                            if (ap == a)
                                flag_2 = 1;
                            break;
                        case 2:
                            if (bp == b)
                                flag_2 = 1;
                            break;
                        case 3:
                            if (cp == c)
                                flag_2 = 1;
                            break;
                        case 12:
                            if (ap == a && bp == b)
                                flag_2 = 1;
                            break;
                        case 13:
                            if (ap == a && cp == c)
                                flag_2 = 1;
                            break;
                        case 23:
                            if (bp == b && cp == c)
                                flag_2 = 1;
                            break;
                        case 123:
                            if (ap == a && bp == b && cp == c)
                                flag_2 = 1;
                            break;
                        default:
                            cout << "Wrong happened here @ TripleP::build_conf_T "
                                    "Same_Particles_gather[k] = "
                                 << k << "\t" << Same_Particles_gather[k] << endl;
                            exit(0);
                    }
                    if (flag_2 < 0)
                        continue;
                    if (this->FI_compare(state[ch][f].F, state[ch][i].I, k) < 0)
                        continue;
                    Etot = E_ap * Sign[k][0] + E_bp * Sign[k][1] + E_cp * Sign[k][2];
                    Etot += E_a * Sign[k][3] + E_b * Sign[k][4] + E_c * Sign[k][5];
                    if (std::abs(Etot) <= E_cut_gather[k])
                    {
                        flag = 1;
                    }
                }

                if (flag > 0)
                {
                    state[ch][i].Ecut_Flag = 1;
                    state[ch][f].Ecut_Flag = 1;
                    TPconf_S.cal_col_ind(ch, f, i, 1);
                }
            }
        }
        TPconf_S.cal_end(ch);
    }

    /*
    std::ofstream file;
    file.open("data/TPconf.dat");
    file << "Total size is : " << TPconf_size << endl;
    file << "File num : " << TPconf_k.size() << endl;
    for (int k = 0; k < TPconf_k.size(); k++) {
      file << "\t === file No. " << k << " ===" << endl;
      for (int ch = 0; ch < TPconf_k[k].size(); ch++) {
        file << "\t \t ch : " << ch << "\t size : " << TPconf_k[k][ch].size()
             << endl;
      }
    }
    for (int ch = 0; ch < TPconf.size(); ch++) {
      file << "\t == channel : " << ch << "\t == " << endl;
      for (int i = 0; i < TPconf[ch].size(); i++) {
        file << i << "\t" << TPconf[ch][i].F << "\t" << TPconf[ch][i].I << endl;
      }
    }
    file.close();/**/

    // &  build TPconf_E
    TPconf_E.resize(file_num);
    for (int k = 0; k < file_num; k++)
    {
        TPconf_E[k].resize(state.size());
        for (int ch = 0; ch < state.size(); ch++)
        {
            if (TPconf_k[k][ch].empty())
                continue;

            for (int i = 0; i < TPconf_k[k][ch].size(); i++)
            {
                int F = TPconf_k[k][ch][i].F;
                int I = TPconf_k[k][ch][i].I;
                if (this->FI_compare(state[ch][F].F, state[ch][I].I, k) < 0)
                    continue;
                int E_f = state[ch][F].E;
                int E_i = state[ch][I].E;
                State_TPconf_E TPconf_E_t;
                TPconf_E_t.E_F = E_f;
                TPconf_E_t.E_I = E_i;
                if (i == 0)
                    TPconf_E[k][ch].push_back(TPconf_E_t);
                int flag = 1;
                for (int j = 0; j < TPconf_E[k][ch].size(); j++)
                {
                    if (TPconf_E_t == TPconf_E[k][ch][j])
                    {
                        flag = 0;
                        break;
                    }
                }
                if (flag == 1)
                    TPconf_E[k][ch].push_back(TPconf_E_t);
            }
        }
    }

    /*file.open("data/TPconf_E.dat");
    file << "TPconf_E : " << endl;
    for (int k = 0; k < file_num; k++) {
      for (int ch = 0; ch < TPconf_E[k].size(); ch++) {
        file << "\t ---- File_num : " << k << " ----- ";
        file << "\t == channel : " << ch << "\t == " << endl;
        for (int i = 0; i < TPconf_E[k][ch].size(); i++) {
          file << i << "\t" << TPconf_E[k][ch][i].E_F << "\t"
               << TPconf_E[k][ch][i].E_I << endl;
        }
      }
    }
    file.close();/**/
    // &  build TPconf_E_tot
    TPconf_E_tot.resize(file_num);
    for (int k = 0; k < file_num; k++)
    {
        for (int ch = 0; ch < state.size(); ch++)
        {
            if (TPconf_E[k][ch].empty())
                continue;
            if (TPconf_E_tot[k].empty())
            {
                TPconf_E_tot[k].push_back(TPconf_E[k][ch][0]);
            }
            for (int i = 0; i < TPconf_E[k][ch].size(); i++)
            {
                int flag = 1;
                for (int j = 0; j < TPconf_E_tot[k].size(); j++)
                {
                    if (TPconf_E[k][ch][i] == TPconf_E_tot[k][j])
                    {
                        flag = 0;
                        break;
                    }
                }
                if (flag == 1)
                    TPconf_E_tot[k].push_back(TPconf_E[k][ch][i]);
            }
        }
    }
    /*file.open("data/TPconf_E_tot.dat");
    file << "TPconf_E_tot : " << endl;
    for (int k = 0; k < file_num; k++) {
      file << "\t ---- File_num : " << k << " ----- " << endl;
      for (int i = 0; i < TPconf_E_tot[k].size(); i++) {
        file << i << "\t" << TPconf_E_tot[k][i].E_F << "\t"
             << TPconf_E_tot[k][i].E_I << endl;
      }
    }
    file.close();/**/
}

void TripleP::build_conf_Tz(SingleP &sp_t, vector<vector<int>> Sign, vector<int> E_cut_gather,
                            vector<int> Same_Particles_gather)
{
    // build TPconf
    // | E_{omega} + E_{hole} - E_{particle} | < Ecut
    // E_Sign [a', b', c', a, b, c] = -1 {particle} +1 {omega or hole}
    /*int s_ap = E_Sign[0];
    int s_bp = E_Sign[1];
    int s_cp = E_Sign[2];
    int s_a = E_Sign[3];
    int s_b = E_Sign[4];
    int s_c = E_Sign[5];*/
    int file_num = Sign.size();
    int ch_num = state_Tz.size();
    /*cout << "Start TripleP::build_conf_Tz file_num : " << file_num
         << "\t ch_num :" << ch_num << endl;/**/
    TPconf_Tz.resize(ch_num);
    TPconf_k_Tz.resize(file_num);
    // this->E_cut_conf = E_cut;
    int TPconf_size = 0;
    for (int k = 0; k < file_num; k++)
    {
        TPconf_k_Tz[k].resize(ch_num);
        for (int ch = 0; ch < ch_num; ch++)
        {
            for (int f = 0; f < state_Tz[ch].size(); f++)
            {
                if (state_Tz[ch][f].F < 0)
                    continue;
                int ap = state_Tz[ch][f].a;
                int bp = state_Tz[ch][f].b;
                int cp = state_Tz[ch][f].c;
                int E_ap = sp_t.state_Tz[ap].E;
                int E_bp = sp_t.state_Tz[bp].E;
                int E_cp = sp_t.state_Tz[cp].E;
                for (int i = 0; i < state_Tz[ch].size(); i++)
                {
                    if (state_Tz[ch][i].I < 0)
                        continue;
                    int a = state_Tz[ch][i].a;
                    int b = state_Tz[ch][i].b;
                    int c = state_Tz[ch][i].c;
                    int E_a = sp_t.state_Tz[a].E;
                    int E_b = sp_t.state_Tz[b].E;
                    int E_c = sp_t.state_Tz[c].E;
                    // vector<int> Etot(file_num);

                    int flag_2 = -1;
                    switch (Same_Particles_gather[k])
                    {
                        case -1: flag_2 = 1; break;
                        case 1:
                            if (ap == a)
                                flag_2 = 1;
                            break;
                        case 2:
                            if (bp == b)
                                flag_2 = 1;
                            break;
                        case 3:
                            if (cp == c)
                                flag_2 = 1;
                            break;
                        case 12:
                            if (ap == a && bp == b)
                                flag_2 = 1;
                            break;
                        case 13:
                            if (ap == a && cp == c)
                                flag_2 = 1;
                            break;
                        case 23:
                            if (bp == b && cp == c)
                                flag_2 = 1;
                            break;
                        case 123:
                            if (ap == a && bp == b && cp == c)
                                flag_2 = 1;
                            break;
                        case -2: flag_2 = 1; break;
                        default:
                            cout << "Wrong happened here @ TripleP::build_conf_Tz "
                                    "Same_Particles_gather[k] = "
                                 << k << "\t" << Same_Particles_gather[k] << endl;
                            exit(0);
                    }
                    if (flag_2 < 0)
                        continue;
                    if (this->FI_compare(state_Tz[ch][f].F, state_Tz[ch][i].I, k) < 0)
                        continue;
                    int Etot = E_ap * Sign[k][0] + E_bp * Sign[k][1] + E_cp * Sign[k][2];
                    Etot += E_a * Sign[k][3] + E_b * Sign[k][4] + E_c * Sign[k][5];
                    int flag = -1;
                    if (std::abs(Etot) <= E_cut_gather[k])
                    {
                        state_Tz[ch][i].Ecut_Flag = 1;
                        state_Tz[ch][f].Ecut_Flag = 1;
                        State_Conf conf_t;
                        conf_t.F = f;
                        conf_t.I = i;
                        conf_t.E_ex = -1;
                        TPconf_Tz[ch].push_back(conf_t);
                        TPconf_k_Tz[k][ch].push_back(conf_t);
                        TPconf_size++;
                    }
                }
            }
        }
    }
    /*
    for (int ch = 0; ch < ch_num; ch++) {
      cout << "ch : " << ch
           << "\t TPconf_Tz[ch].size() : " << TPconf_Tz[ch].size() << endl;
    }
    cout << "Finshed build_conf_Tz " << endl;/**/
    /*std::ofstream file;
    file.open("data/TPconf_Tz.dat");
    file << "Total_Tz size is : " << TPconf_size << endl;
    for (int ch = 0; ch < TPconf_Tz.size(); ch++) {
      file << "\t == channel : " << ch << "\t == " << endl;
      for (int i = 0; i < TPconf_Tz[ch].size(); i++) {
        file << i << "\t" << TPconf_Tz[ch][i].F << "\t" << TPconf_Tz[ch][i].I
             << endl;
      }
    }
    file.close();/**/
    // &  build TPconf_E
    TPconf_E_Tz.resize(file_num);
    for (int k = 0; k < file_num; k++)
    {
        TPconf_E_Tz[k].resize(state_Tz.size());
        for (int ch = 0; ch < state_Tz.size(); ch++)
        {
            if (TPconf_k_Tz[k][ch].empty())
                continue;

            for (int i = 0; i < TPconf_k_Tz[k][ch].size(); i++)
            {
                int F = TPconf_k_Tz[k][ch][i].F;
                int I = TPconf_k_Tz[k][ch][i].I;
                if (this->FI_compare(state_Tz[ch][F].F, state_Tz[ch][I].I, k) < 0)
                    continue;
                int E_f = state_Tz[ch][F].E;
                int E_i = state_Tz[ch][I].E;
                State_TPconf_E TPconf_E_t;
                TPconf_E_t.E_F = E_f;
                TPconf_E_t.E_I = E_i;
                if (i == 0)
                    TPconf_E_Tz[k][ch].push_back(TPconf_E_t);
                int flag = 1;
                for (int j = 0; j < TPconf_E_Tz[k][ch].size(); j++)
                {
                    if (TPconf_E_t == TPconf_E_Tz[k][ch][j])
                    {
                        flag = 0;
                        break;
                    }
                }
                if (flag == 1)
                    TPconf_E_Tz[k][ch].push_back(TPconf_E_t);
            }
        }
    }
    /*
      file.open("data/TPconf_E_Tz.dat");
      file << "TPconf_E_Tz : " << endl;
      for (int k = 0; k < file_num; k++) {
        for (int ch = 0; ch < TPconf_E_Tz[k].size(); ch++) {
          file << "\t ---- File_num : " << k << " ----- ";
          file << "\t == channel : " << ch << "\t == " << endl;
          for (int i = 0; i < TPconf_E_Tz[k][ch].size(); i++) {
            file << i << "\t" << TPconf_E_Tz[k][ch][i].E_F << "\t"
                 << TPconf_E_Tz[k][ch][i].E_I << endl;
          }
        }
      }
      file.close();/**/
}

void TripleP::build_conf_Tz_S(SingleP &sp_t, vector<vector<int>> Sign, vector<int> E_cut_gather,
                              vector<int> Same_Particles_gather)
{
    // build TPconf
    // | E_{omega} + E_{hole} - E_{particle} | < Ecut
    // E_Sign [a', b', c', a, b, c] = -1 {particle} +1 {omega or hole}
    /*int s_ap = E_Sign[0];
    int s_bp = E_Sign[1];
    int s_cp = E_Sign[2];
    int s_a = E_Sign[3];
    int s_b = E_Sign[4];
    int s_c = E_Sign[5];*/
    int file_num = Sign.size();
    int ch_num = state_Tz.size();
    cout << "Start TripleP::build_conf_Tz_S file_num : " << file_num << "\t ch_num :" << ch_num << endl;
    TPconf_Tz_S.cal_init(ch_num, 0);

    int TPconf_size = 0;

    for (int ch = 0; ch < ch_num; ch++)
    {
        int size = state_Tz[ch].size();
        TPconf_Tz_S.cal_beg(size, size);
        for (int f = 0; f < size; f++)
        {
            TPconf_Tz_S.cal_row_off(ch, f);
            if (state_Tz[ch][f].F < 0)
                continue;
            int ap = state_Tz[ch][f].a;
            int bp = state_Tz[ch][f].b;
            int cp = state_Tz[ch][f].c;
            int E_ap = sp_t.state_Tz[ap].E;
            int E_bp = sp_t.state_Tz[bp].E;
            int E_cp = sp_t.state_Tz[cp].E;
            for (int i = 0; i < size; i++)
            {
                if (state_Tz[ch][i].I < 0)
                    continue;
                int a = state_Tz[ch][i].a;
                int b = state_Tz[ch][i].b;
                int c = state_Tz[ch][i].c;
                int E_a = sp_t.state_Tz[a].E;
                int E_b = sp_t.state_Tz[b].E;
                int E_c = sp_t.state_Tz[c].E;

                int flag = -1;
                for (int k = 0; k < file_num; k++)
                {
                    int flag_2 = -1;
                    switch (Same_Particles_gather[k])
                    {
                        case -1: flag_2 = 1; break;
                        case 1:
                            if (ap == a)
                                flag_2 = 1;
                            break;
                        case 2:
                            if (bp == b)
                                flag_2 = 1;
                            break;
                        case 3:
                            if (cp == c)
                                flag_2 = 1;
                            break;
                        case 12:
                            if (ap == a && bp == b)
                                flag_2 = 1;
                            break;
                        case 13:
                            if (ap == a && cp == c)
                                flag_2 = 1;
                            break;
                        case 23:
                            if (bp == b && cp == c)
                                flag_2 = 1;
                            break;
                        case 123:
                            if (ap == a && bp == b && cp == c)
                                flag_2 = 1;
                            break;
                        case -2: flag_2 = 1; break;
                        default:
                            cout << "Wrong happened here @ TripleP::build_conf_Tz "
                                    "Same_Particles_gather[k] = "
                                 << k << "\t" << Same_Particles_gather[k] << endl;
                            exit(0);
                    }
                    if (flag_2 < 0)
                        continue;
                    if (this->FI_compare(state_Tz[ch][f].F, state_Tz[ch][i].I, k) < 0)
                        continue;
                    int Etot = E_ap * Sign[k][0] + E_bp * Sign[k][1] + E_cp * Sign[k][2];
                    Etot += E_a * Sign[k][3] + E_b * Sign[k][4] + E_c * Sign[k][5];

                    if (std::abs(Etot) <= E_cut_gather[k])
                    {
                        flag = 1;
                    }
                }
                if (flag > 0)
                {
                    state_Tz[ch][i].Ecut_Flag = 1;
                    state_Tz[ch][f].Ecut_Flag = 1;
                    TPconf_Tz_S.cal_col_ind(ch, f, i, 1);
                }
            }
        }
        TPconf_Tz_S.cal_end(ch);
    }

    cout << "Finshed build_conf_Tz_S " << endl;
}

void TripleP::find_E_Jac_conf(vector<vector<int>> &E_cut_conf_t)
{
    int file_num = this->TPconf_E_tot.size();
    if (file_num < 1)
    {
        cout << "Wrong @ TripleP::find_E_Jac_conf " << endl;
        cout << "\t this->TPconf_E_tot.size() <1 " << endl;
    }
    for (int k = 0; k < file_num; k++)
    {
        int size = TPconf_E_tot[k].size();
        {
            for (int i = 0; i < size; i++)
            {
                int E_F = TPconf_E_tot[k][i].E_F;
                int E_I = TPconf_E_tot[k][i].E_I;
                int flag = -1;
                int E_min = std::min(E_F, E_I);
                int E_Diff = 0;
                if (E_F <= E_I)
                {
                    E_Diff = E_I - E_F;
                    flag = 1;
                }
                else
                {
                    E_Diff = E_F - E_I;
                    flag = 2;
                }
                for (int E_1 = 0; E_1 <= E_min; E_1++)
                {
                    int E_2 = E_1 + E_Diff;
                    int E_F_t = -1;
                    int E_I_t = -1;
                    if (flag == 1)
                    {
                        E_F_t = E_1;
                        E_I_t = E_2;
                    }
                    else
                    {
                        E_F_t = E_2;
                        E_I_t = E_1;
                    }
                    int flag_2 = 1;
                    int E_size = E_cut_conf_t.size();
                    for (int j = 0; j < E_size; j++)
                    {
                        if ((E_cut_conf_t[j][0] == E_F_t) && (E_cut_conf_t[j][1] == E_I_t))
                        {
                            flag_2 = -1;
                            break;
                        }
                    }
                    // cout << "E_F_t : " << E_F_t << "\t E_I_t" << E_I_t
                    //      << "\t flag_2 : " << flag_2 << endl;
                    if (flag_2 == 1)
                    {
                        vector<int> vec_t(2);
                        vec_t[0] = E_F_t;
                        vec_t[1] = E_I_t;
                        E_cut_conf_t.push_back(vec_t);
                    }
                }
            }
        }
    }
    this->E_Jac_conf = E_cut_conf_t;
}

void TripleP::sort()
{
    // Sort state
    auto it = state.begin();
    while (it != state.end())
    {
        if (it->empty())
        {
            it = state.erase(it);
        }
        else
        {
            it++;
        }
    }
    int chan_size = state.size();
    for (int i = 0; i < chan_size; i++)
    {
        stable_sort(state[i].begin(), state[i].end(),
                    [](State_TP a, State_TP b)
                    {
                        return (1000000 * a.E + 100000 * a.Tab_2 + 10000 * a.Jab_2 + 100 * a.a + a.b + 0.01 * a.c +
                                0.001 * a.T_2z) < (1000000 * b.E + 100000 * b.Tab_2 + 10000 * b.Jab_2 + 100 * b.a +
                                                   b.b + 0.01 * b.c + 0.001 * b.T_2z);
                    });
        int index = 0;
        for (int j = 0; j < state[i].size(); j++)
        {
            state[i][j].index = index;
            index++;
        }
    }

    // cout<<"good? 1 "<<endl;
    // Rebuild Channel
    chan_size = state.size();
    channel.clear();

    int all_size_T_t = 0;
    for (int i = 0; i < chan_size; i++)
    {
        all_size_T_t += state[i].size();
    }
    this->all_size_T = all_size_T_t;

    channel.resize(chan_size);

    for (int i = 0; i < chan_size; i++)
    {
        if (state[i].empty())
        {
            channel[i].num = 0;
            channel[i].J_2 = 0;
            channel[i].T_2 = 0;
            channel[i].E_min = 0;
            channel[i].E_max = 0;
            // channel.erase(i);
        }
        else
        {
            channel[i].num = state[i].size();
            channel[i].J_2 = state[i][0].J_2;
            channel[i].T_2 = state[i][0].T_2;
            int E_min = state[i][0].E;
            int E_max = state[i][0].E;
            for (int j = 0; j < state[i].size(); j++)
            {
                if (E_min > state[i][j].E)
                    E_min = state[i][j].E;
                if (E_max < state[i][j].E)
                    E_max = state[i][j].E;
            }
            channel[i].E_min = E_min;
            channel[i].E_max = E_max;
        }
    }
    // cout<<"good? 2 "<<endl;

    // mark the indexE
    for (int i = 0; i < chan_size; i++)
    {
        int Emin = channel[i].E_min;
        int Emax = channel[i].E_max;
        channel[i].indexE.resize(Emax + 1);
        channel[i].indexE_beg.resize(Emax + 1);
        int flag = 1;
        for (int j = 0; j < state[i].size(); j++)
        {
            channel[i].indexE[state[i][j].E] = state[i][j].index;
        }
        for (int E = Emin; E <= Emax; E++)
        {
            int indexE_beg = 0;
            for (int j = 0; j < state[i].size(); j++)
            {
                if (state[i][j].E == E)
                {
                    indexE_beg = j;
                    break;
                }
            }
            channel[i].indexE_beg[E] = indexE_beg;
        }
    }
    // mark channel_TP.E_min/max_F/I
    for (int ch = 0; ch < chan_size; ch++)
    {
        int Emin_f_t = 100;
        int Emin_i_t = 100;
        int Emax_f_t = 0;
        int Emax_i_t = 0;
        int Emax_t = 0;
        int Emin_t = 100;

        for (int i = 0; i < state[ch].size(); i++)
        {
            int E_t = state[ch][i].E;
            if (Emin_t > E_t)
                Emin_t = E_t;
            if (Emax_t < E_t)
                Emax_t = E_t;
            if (state[ch][i].F > 0)
            {
                Emin_f_t = Emin_t;
                Emax_f_t = Emax_t;
            }
            if (state[ch][i].I > 0)
            {
                Emin_i_t = Emin_t;
                Emax_i_t = Emax_t;
            }
        }

        this->channel[ch].E_min_F = Emin_f_t;
        this->channel[ch].E_min_I = Emin_i_t;
        this->channel[ch].E_max_F = Emax_f_t;
        this->channel[ch].E_max_I = Emax_i_t;
    }
    // cout<<"good? 3 "<<endl;

    // Find J2_max
    int J2_max_t = 1;
    for (int i = 0; i < chan_size; i++)
    {
        if (channel[i].J_2 > J2_max_t)
            J2_max_t = channel[i].J_2;
    }
    // cout<<"good? 4 "<<endl;

    this->J2_max_TP = J2_max_t;
    // cout<<"J2_max = "<<J2_max<<"\t J2_max_TP = "<<J2_max_TP<<endl;
    // calulate JT2channel
    JT2channel.resize(2); // 0: T=0.5; 1:T=1.5
    for (int i = 0; i <= 1; i++)
    {
        int T_2 = i * 2 + 1;
        JT2channel[i].resize(J2_max_TP + 1);
        for (int j = 0; j < JT2channel[i].size(); j++)
            JT2channel[i][j] = -1;
        for (int J2 = 1; J2 <= J2_max_TP; J2 = J2 + 2)
        {
            JT2channel[i][J2] = -1;
            for (int k = 0; k < channel.size(); k++)
            {
                if (channel[k].T_2 == T_2 && channel[k].J_2 == J2)
                {
                    JT2channel[i][J2] = k;
                    break;
                }
            }
        }
    }
    // cout<<"good? 5 "<<endl;

    int Emax_f = -1;
    int Emax_i = -1;
    int Emin_f = 100;
    int Emin_i = 100;
    for (int ch = 0; ch < state.size(); ch++)
    {
        for (int i = 0; i < state[ch].size(); i++)
        {
            int E = state[ch][i].E;
            if (state[ch][i].F > 0 && E > Emax_f)
            {
                Emax_f = E;
            }
            if (state[ch][i].F > 0 && E < Emin_f)
            {
                Emin_f = E;
            }
            if (state[ch][i].I > 0 && E > Emax_i)
            {
                Emax_i = E;
            }
            if (state[ch][i].I > 0 && E < Emin_i)
            {
                Emin_i = E;
            }
        }
    }
    if (Emax_f < 0 || Emax_i < 0 || Emin_f > 50 || Emin_i > 50)
    {
        cout << "Wrong happened at  TripleP::Select_FI_T " << endl;
        cout << "Emax : " << Emax_f << "\t " << Emax_i << "\t Emin : " << Emin_f << "\t" << Emin_i << endl;
        exit(0);
    }
    this->Emax_Final = Emax_f;
    this->Emax_Init = Emax_i;
    this->Emin_Final = Emin_f;
    this->Emin_Init = Emin_i;
    this->Emax = std::max(Emax_f, Emax_i);
    // cout<<"good? 6 "<<endl;
}

void TripleP::sort_Tz()
{
    auto it = state_Tz.begin();
    while (it != state_Tz.end())
    {
        if (it->empty())
        {
            it = state_Tz.erase(it);
        }
        else
        {
            it++;
        }
    }
    int chan_size = state_Tz.size();
    for (int i = 0; i < chan_size; i++)
    {
        stable_sort(state_Tz[i].begin(), state_Tz[i].end(),
                    [](State_TP a, State_TP b)
                    {
                        return (100000 * a.E + 10000 * a.Jab_2 + 100 * a.a + a.b + 0.01 * a.c + 0.001 * a.Tab_2z +
                                0.0001 * a.T_2z) < (100000 * b.E + 10000 * b.Jab_2 + 100 * b.a + b.b + 0.01 * b.c +
                                                    0.001 * b.Tab_2z + 0.0001 * b.T_2z);
                    });
        int index = 0;
        for (int j = 0; j < state_Tz[i].size(); j++)
        {
            state_Tz[i][j].index = index;
            index++;
        }
    }

    // Rebuild channel
    chan_size = state_Tz.size();
    channel_Tz.clear();

    int all_size_Tz_t = 0;
    for (int i = 0; i < chan_size; i++)
    {
        all_size_Tz += chan_size;
    }
    this->all_size_Tz = all_size_Tz_t;

    channel_Tz.resize(chan_size);

    for (int i = 0; i < chan_size; i++)
    {
        if (state_Tz[i].empty())
        {
            channel_Tz[i].num = 0;
            channel_Tz[i].J_2 = 0;
            channel_Tz[i].T_2z = 0;
            channel_Tz[i].E_min = 0;
            channel_Tz[i].E_max = 0;
        }
        else
        {
            channel_Tz[i].num = state_Tz[i].size();
            channel_Tz[i].J_2 = state_Tz[i][0].J_2;
            channel_Tz[i].T_2z = state_Tz[i][0].T_2z;
            int E_min = state_Tz[i][0].E;
            int E_max = state_Tz[i][0].E;
            for (int j = 0; j < state_Tz[i].size(); j++)
            {
                if (E_min > state_Tz[i][j].E)
                    E_min = state_Tz[i][j].E;
                if (E_max < state_Tz[i][j].E)
                    E_max = state_Tz[i][j].E;
            }
            channel_Tz[i].E_min = E_min;
            channel_Tz[i].E_max = E_max;
        }
    }

    // mark the indexE
    for (int i = 0; i < chan_size; i++)
    {
        int Emin = channel_Tz[i].E_min;
        int Emax = channel_Tz[i].E_max;
        channel_Tz[i].indexE.resize(Emax + 1);
        channel_Tz[i].indexE_beg.resize(Emax + 1);
        int flag = 1;
        for (int j = 0; j < state_Tz[i].size(); j++)
        {
            channel_Tz[i].indexE[state_Tz[i][j].E] = state_Tz[i][j].index;
        }
        for (int E = Emin; E <= Emax; E++)
        {
            int indexE_beg = 0;
            for (int j = 0; j < state_Tz[i].size(); j++)
            {
                if (state_Tz[i][j].E == E)
                {
                    indexE_beg = j;
                    break;
                }
            }
            channel_Tz[i].indexE_beg[E] = indexE_beg;
        }
    } /**/
}
int TripleP::FindC(int J2, int T2)
{
    // Find Channel with J2 T2
    int Tx = 0;
    if (T2 == 3)
        Tx = 1; // 0: Tx=0.5; 1:Tx=1.5

    if (J2 > JT2channel[Tx].size())
    {
        cout << "wrong at find channel in TripleP::FindC " << endl;
        cout << "\t J2 = " << J2 << "\t T2 = " << T2 << endl;
        exit(0);
    }
    return JT2channel[Tx][J2];
    /*if (size == 0)
      return -1;
    int front = 0;
    int end = size - 1;
    int mid = size / 2 - 1;
    if (T2 == 1) {
      end = mid;
      mid = floor((end - front) / 2) + front;
    } else {
      front = mid + 1;
      mid = floor((end - front) / 2) + front;
    }
    while (front < end && channel[mid].J_2 != J2) {
      if (channel[mid].J_2 < J2)
        front = mid + 1;
      if (channel[mid].J_2 > J2)
        end = mid - 1;
      mid = (front + end) / 2;
    }
    if (channel[mid].J_2 != J2) {
      cout << "wrong at find channel in TripleP::FindC " << endl;
      cout << "\t J2 = " << J2 << "\t T2 = " << T2 << endl;
      exit(0);
    } else {
      return mid;
    }/**/
}
int TripleP::FindC_not_exit(int J2, int T2)
{
    // Find Channel with J2 T2
    int Tx = 0;
    if (T2 == 3)
        Tx = 1; // 0: Tx=0.5; 1:Tx=1.5

    if (J2 > JT2channel[Tx].size())
    {
        return -1;
    }
    else
    {
        return JT2channel[Tx][J2];
    }
}
int TripleP::FindC_Tz(int J2, int T_2z)
{
    // Find Channel with J2 T2
    int res = -1;
    int size = channel_Tz.size();
    if (size == 0)
        return -1;
    for (int i = 0; i < size; i++)
    {
        if (J2 == channel_Tz[i].J_2 && T_2z == channel_Tz[i].T_2z)
        {
            res = i;
            break;
        }
    }
    if (res == -1)
    {
        cout << "wrong at find channel in TripleP::FindC_Tz " << endl;
        cout << "\t J2 = " << J2 << "\t T_2z = " << T_2z << endl;
        exit(0);
    }
    return res;
}

int TripleP::FindTP_Tz(int J2, int T_2z, int J2ab, int a, int b, int c)
{
    int index = -1;
    int ch_Tz = FindC_Tz(J2, T_2z);
    int size = state_Tz[ch_Tz].size();
    for (int i = 0; i < size; i++)
    {
        int J2ab_t = state_Tz[ch_Tz][i].Jab_2;
        int a_t = state_Tz[ch_Tz][i].a;
        int b_t = state_Tz[ch_Tz][i].b;
        int c_t = state_Tz[ch_Tz][i].c;
        if (J2ab_t != J2ab || a_t != a)
            continue;
        if (b_t != b || c_t != c)
            continue;
        index = i;
        break;
    }
    if (index == -1)
    {
        cout << "wrong at find TP in TripleP::FindTP_Tz " << endl;
        cout << "J2 = " << J2 << "\t T_2z = " << T_2z << "\t ch_Tz = " << ch_Tz << "\t J2ab = " << J2ab
             << "\t a = " << a << "\t b = " << b << "\t c = " << c << endl;
        exit(0);
    }
    return index;
}

int TripleP::FindTP_not_exit(int ch, int J2ab, int T2ab, int a, int b, int c)
{
    int index = -1;
    int size = state[ch].size();
    for (int i = 0; i < size; i++)
    {
        int J2ab_t = state[ch][i].Jab_2;
        int T2ab_t = state[ch][i].Tab_2;
        if (J2ab_t != J2ab || T2ab_t != T2ab)
            continue;
        int a_t = state[ch][i].a;
        int b_t = state[ch][i].b;
        int c_t = state[ch][i].c;

        if (a_t != a || b_t != b || c_t != c)
            continue;
        index = i;
        break;
    }
    return index;
}

void TripleP::print()
{
    for (int i = 0; i < channel.size(); i++)
    {
        cout << "===== JT channel : =====" << i << endl;
        cout << "T2 \t"
             << "T2ab \t"
             << "J2 \t"
             << "J2ab \t"
             << "a \t"
             << "b \t"
             << "c \t"
             << "E \t"
             << "index" << endl;
        for (int j = 0; j < state[i].size(); j++)
        {
            cout << state[i][j].T_2 << "\t";
            cout << state[i][j].Tab_2 << "\t";
            cout << state[i][j].J_2 << "\t";
            cout << state[i][j].Jab_2 << "\t";
            cout << state[i][j].a << "\t";
            cout << state[i][j].b << "\t";
            cout << state[i][j].c << "\t";
            cout << state[i][j].E << "\t";
            cout << state[i][j].index << "\t";
            cout << endl;
        }
    }
}

void TripleP::print(int channel_num)
{
    // for(int i=0;i<channel.size();i++){
    int i = channel_num;
    cout << "===== JT channel : =====" << i << endl;
    cout << "T2 \t"
         << "T2ab \t"
         << "J2 \t"
         << "Jab \t"
         << "a \t"
         << "b \t"
         << "c \t"
         << "E \t"
         << "index" << endl;
    for (int j = 0; j < state[i].size(); j++)
    {
        cout << state[i][j].T_2 << "\t";
        cout << state[i][j].Tab_2 << "\t";
        cout << state[i][j].J_2 << "\t";
        cout << state[i][j].Jab_2 << "\t";
        cout << state[i][j].a << "\t";
        cout << state[i][j].b << "\t";
        cout << state[i][j].c << "\t";
        cout << state[i][j].E << "\t";
        cout << state[i][j].index << "\t";
        cout << endl;
    }
    //}
}

void TripleP::print(std::string filename)
{
    std::ofstream file;
    file.open(filename);
    file << "a b c JJ-coupling state" << endl;
    file << "Energy cut-off is : " << Emax << " ( hbar-omega )" << endl;
    file << "total number of basis is : " << endl;
    int total_num = 0;
    for (int i = 0; i < state.size(); i++)
    {
        total_num += state[i].size();
    }
    file << total_num << endl;
    file << channel.size() << "\t channel number" << endl;
    for (int i = 0; i < channel.size(); i++)
    {
        file << state[i].size() << "\t";
    }
    file << endl;
    for (int i = 0; i < state.size(); i++)
    {
        file << "===== JT channel : =====" << i << endl;
        file << "T2 \t"
             << "T2ab \t"
             << "J2 \t"
             << "Jab \t"
             << "a \t"
             << "b \t"
             << "c \t"
             << "E \t"
             << "T2z \t"
             << "index" << endl;
        //<< "F \t"
        //<< "I \t" << endl;
        for (int j = 0; j < state[i].size(); j++)
        {
            file << state[i][j].T_2 << "\t";
            file << state[i][j].Tab_2 << "\t";
            file << state[i][j].J_2 << "\t";
            file << state[i][j].Jab_2 << "\t";
            file << state[i][j].a << "\t";
            file << state[i][j].b << "\t";
            file << state[i][j].c << "\t";
            file << state[i][j].E << "\t";
            file << state[i][j].T_2z << "\t";
            file << state[i][j].index << "\t";
            file << state[i][j].F << "\t";
            file << state[i][j].I << "\t";
            /*if (state[i][j].F == 1)
              file << "*";
            file << "\t";
            if (state[i][j].I == 1)
              file << "* \t";/**/
            file << endl;
        }
    }
    file.close();
}

void TripleP::print_Tz(std::string filename)
{
    std::ofstream file;
    file.open(filename);
    file << "a b c JJ-coupling state_Tz" << endl;
    file << "Energy cut-off is : " << Emax << " ( hbar-omega )" << endl;
    file << "total number of basis is : " << endl;
    int total_num = 0;
    for (int i = 0; i < state_Tz.size(); i++)
    {
        total_num += state_Tz[i].size();
    }
    file << total_num << endl;
    file << channel_Tz.size() << "\t channel_Tz number" << endl;
    for (int i = 0; i < channel_Tz.size(); i++)
    {
        file << state_Tz[i].size() << "\t";
    }
    file << endl;
    for (int i = 0; i < channel_Tz.size(); i++)
    {
        file << "===== J channel_Tz : =====" << i << endl;
        file << "J2 \t"
             << "Jab \t"
             << "a \t"
             << "b \t"
             << "c \t"
             << "E \t"
             << "T2ab_z \t"
             << "T2z \t"
             << "index \t F\t I" << endl;
        for (int j = 0; j < state_Tz[i].size(); j++)
        {
            file << state_Tz[i][j].J_2 << "\t";
            file << state_Tz[i][j].Jab_2 << "\t";
            file << state_Tz[i][j].a << "\t";
            file << state_Tz[i][j].b << "\t";
            file << state_Tz[i][j].c << "\t";
            file << state_Tz[i][j].E << "\t";
            file << state_Tz[i][j].Tab_2z << "\t";
            file << state_Tz[i][j].T_2z << "\t";
            file << state_Tz[i][j].index << "\t";
            file << state_Tz[i][j].F << "\t";
            file << state_Tz[i][j].I << "\t";

            /*if (state_Tz[i][j].F > 0)
              file << "*";
            file << "\t";
            if (state_Tz[i][j].I > 0)
              file << "* \t";/**/

            file << endl;
        }
    }
    file.close();
}

void TripleP::print_TzM(std::string filename)
{
    std::ofstream file;
    file.open(filename);
    file << "a b c m-scheme state_TzM" << endl;
    file << "Energy cut-off is : " << Emax << " ( hbar-omega )" << endl;
    file << "total number of basis is : " << endl;
    int total_num = 0;
    file << state_TzM.size() << endl;

    file << "T2z \t"
         << "J2m \t"
         << "a \t"
         << "b \t"
         << "c \t"
         << "T2ab_z \t"
         << "J2ab_m \t"
         << "E \t"
         << "index" << endl;
    for (int j = 0; j < state_TzM.size(); j++)
    {
        file << state_TzM[j].T_2z << "\t";
        file << state_TzM[j].J_2m << "\t";
        file << state_TzM[j].a_m << "\t";
        file << state_TzM[j].b_m << "\t";
        file << state_TzM[j].c_m << "\t";
        file << state_TzM[j].Tab_2z << "\t";
        file << state_TzM[j].Jab_2m << "\t";
        file << state_TzM[j].E << "\t";
        file << state_TzM[j].index << "\t";
        file << endl;
    }
    file.close();
}

void TripleP::print_channel()
{
    int size = this->channel.size();
    cout << " TripleP channel Total Num: " << size << endl;
    cout << "index \t"
         << "num \t"
         << "J2 \t"
         << "T_2 \t"
         << "E_min \t"
         << "E_max \t" << endl;
    for (int i = 0; i < size; i++)
    {
        cout << i << "\t" << channel[i].num << "\t" << channel[i].J_2 << "\t" << channel[i].T_2 << "\t"
             << channel[i].E_min << "\t" << channel[i].E_max << endl;
    }
}
void TripleP::print_channel(std::string filename)
{
    std::ofstream file;
    file.open(filename);
    int size = this->channel.size();
    file << " TP channel Total Num: " << size << endl;
    file << "index \t"
         << "num \t"
         << "J2 \t"
         << "T_2 \t"
         << "E_min \t"
         << "E_max \t" << endl;
    for (int i = 0; i < size; i++)
    {
        file << i << "\t" << channel[i].num << "\t" << channel[i].J_2 << "\t" << channel[i].T_2 << "\t"
             << channel[i].E_min << "\t" << channel[i].E_max << endl;
    }
    file << "E_min and E_max index:" << endl;
    file << "\t \t   "
         << "E : 0\t1\t2 \t3 \t4 \t5 ....." << endl;
    for (int i = 0; i < size; i++)
    {
        file << "channel : " << i << endl;
        file << "\t E_min index : ";
        for (int j = 0; j < channel[i].indexE_beg.size(); j++)
        {
            file << channel[i].indexE_beg[j] << "\t";
        }
        file << endl;
        file << "\t E_max index : ";
        for (int j = 0; j < channel[i].indexE.size(); j++)
        {
            file << channel[i].indexE[j] << "\t";
        }
        file << endl;
    }
    file.close();
}

void TripleP::print_channel_Tz(std::string filename)
{
    std::ofstream file;
    file.open(filename);
    int size = this->channel_Tz.size();
    file << " TP channel_Tz Total Num: " << size << endl;
    file << "index \t"
         << "num \t"
         << "J2 \t"
         << "T_2z \t"
         << "E_min \t"
         << "E_max \t" << endl;
    for (int i = 0; i < size; i++)
    {
        file << i << "\t" << channel_Tz[i].num << "\t" << channel_Tz[i].J_2 << "\t" << channel_Tz[i].T_2z << "\t"
             << channel_Tz[i].E_min << "\t" << channel_Tz[i].E_max << endl;
    }
    file << "E_min and E_max index:" << endl;
    file << "\t \t   "
         << "E : 0\t1\t2 \t3 \t4 \t5 ....." << endl;
    for (int i = 0; i < size; i++)
    {
        file << "channel : " << i << endl;
        file << "\t E_min index : ";
        for (int j = 0; j < channel_Tz[i].indexE_beg.size(); j++)
        {
            file << channel_Tz[i].indexE_beg[j] << "\t";
        }
        file << endl;
        file << "\t E_max index : ";
        for (int j = 0; j < channel_Tz[i].indexE.size(); j++)
        {
            file << channel_Tz[i].indexE[j] << "\t";
        }
        file << endl;
    }
    file.close();
}
void TripleP::print_TPconf_info(std::string filename1, std::string filename2, std::string filename3)
{
    std::ofstream file;
    // file.open("data/TPconf.dat");
    file.open(filename1);
    int TPconf_size = 0;
    int TPconf_size_k = 0;
    int file_num = TPconf_k.size();
    for (int ch = 0; ch < this->TPconf.size(); ch++)
    {
        TPconf_size += this->TPconf[ch].size();
    }
    for (int k = 0; k < this->TPconf_k.size(); k++)
    {
        for (int ch = 0; ch < this->TPconf_k[k].size(); ch++)
        {
            TPconf_size_k += this->TPconf_k[k][ch].size();
        }
    }
    file << "TPconf_size  : " << TPconf_size << "\t TPconf_size_k : " << TPconf_size_k << endl;
    file << "File num : " << TPconf_k.size() << endl;
    for (int k = 0; k < TPconf_k.size(); k++)
    {
        file << "\t === file No. " << k << " ===" << endl;
        for (int ch = 0; ch < TPconf_k[k].size(); ch++)
        {
            file << "\t \t ch : " << ch << "\t size : " << TPconf_k[k][ch].size() << endl;
        }
    }
    for (int ch = 0; ch < TPconf.size(); ch++)
    {
        file << "\t == channel : " << ch << "\t == " << endl;
        for (int i = 0; i < TPconf[ch].size(); i++)
        {
            file << i << "\t" << TPconf[ch][i].F << "\t" << TPconf[ch][i].I << endl;
        }
    }
    file.close();
    // file.open("data/TPconf_E.dat");
    file.open(filename2);
    file << "TPconf_E : " << endl;
    for (int k = 0; k < file_num; k++)
    {
        for (int ch = 0; ch < TPconf_E[k].size(); ch++)
        {
            file << "\t ---- File_num : " << k << " ----- ";
            file << "\t == channel : " << ch << "\t == " << endl;
            for (int i = 0; i < TPconf_E[k][ch].size(); i++)
            {
                file << i << "\t" << TPconf_E[k][ch][i].E_F << "\t" << TPconf_E[k][ch][i].E_I << endl;
            }
        }
    }
    file.close();
    // file.open("data/TPconf_E_tot.dat");
    file.open(filename3);
    file << "TPconf_E_tot : " << endl;
    for (int k = 0; k < file_num; k++)
    {
        file << "\t ---- File_num : " << k << " ----- " << endl;
        for (int i = 0; i < TPconf_E_tot[k].size(); i++)
        {
            file << i << "\t" << TPconf_E_tot[k][i].E_F << "\t" << TPconf_E_tot[k][i].E_I << endl;
        }
    }
    file.close();
}

void TripleP::print_TPconf_info_Tz(std::string filename1, std::string filename2)
{
    int TPconf_size_Tz = 0;
    int TPconf_size_k_Tz = 0;
    int file_num = TPconf_k_Tz.size();
    for (int ch = 0; ch < this->TPconf_Tz.size(); ch++)
    {
        TPconf_size_Tz += this->TPconf_Tz[ch].size();
    }
    for (int k = 0; k < this->TPconf_k_Tz.size(); k++)
    {
        for (int ch = 0; ch < this->TPconf_k_Tz[k].size(); ch++)
        {
            TPconf_size_k_Tz += this->TPconf_k_Tz[k][ch].size();
        }
    }

    std::ofstream file;
    // file.open("data/TPconf_Tz.dat");
    file.open(filename1);
    file << "TPconf_size_Tz : " << TPconf_size_Tz << "\t TPconf_size_k_Tz : " << TPconf_size_k_Tz << endl;
    for (int k = 0; k < TPconf_k_Tz.size(); k++)
    {
        file << "\t === file No. " << k << " ===" << endl;
        for (int ch = 0; ch < TPconf_k_Tz[k].size(); ch++)
        {
            file << "\t \t ch : " << ch << "\t size : " << TPconf_k_Tz[k][ch].size() << endl;
        }
    }

    for (int ch = 0; ch < TPconf_Tz.size(); ch++)
    {
        file << "\t == channel : " << ch << "\t == " << endl;
        for (int i = 0; i < TPconf_Tz[ch].size(); i++)
        {
            file << i << "\t" << TPconf_Tz[ch][i].F << "\t" << TPconf_Tz[ch][i].I << endl;
        }
    }
    file.close();

    // file.open("data/TPconf_E_Tz.dat");
    file.open(filename1);
    file << "TPconf_E_Tz : " << endl;
    for (int k = 0; k < file_num; k++)
    {
        for (int ch = 0; ch < TPconf_E_Tz[k].size(); ch++)
        {
            file << "\t ---- File_num : " << k << " ----- ";
            file << "\t == channel : " << ch << "\t == " << endl;
            for (int i = 0; i < TPconf_E_Tz[k][ch].size(); i++)
            {
                file << i << "\t" << TPconf_E_Tz[k][ch][i].E_F << "\t" << TPconf_E_Tz[k][ch][i].E_I << endl;
            }
        }
    }
    file.close();
}

int TripleP::Tri(int &j2a, int &j2b, int &j2c)
{
    // I+J>=K, I+K>=J, J+K>=I,
    // I/2+J/2+K/2 = INTEGER.
    // TRI=1, WHEN TRIADIC CONDITION IS FULFILLED, TRI=-1 OTHERWISE
    int L2 = j2a + j2b + j2c;
    if (int(L2) != (L2 / 2) * 2)
        return -1;
    L2 = L2 / 2;
    if (j2a * j2b * j2c < 0)
        return -1;
    if ((L2 - j2a) * (L2 - j2b) * (L2 - j2c) < 0)
        return -1;
    return 1;
}

int TripleP::TzDiff(State_TP &A, State_TP &B)
{
    int res = -1;
    if (A.a != B.a || A.b != B.b || A.c != B.c)
        return res;
    if (A.Jab_2 != B.Jab_2 || A.Tab_2 != B.Tab_2)
        return res;
    if (A.J_2 != B.J_2 || A.T_2 != B.T_2 || A.E != B.E)
        return res;
    res = 1;
    return res;
}

} // end namespace ghf
