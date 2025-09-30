#include "stdio.h"
#include "string.h"
#ifdef _WIN32
#include "windows.h"
#endif

int A_0[] = {   0,      176,    523,    750,    1022,   1374,   1557,   1964,
                2044,   2436,   2706,   2964,   3066,   3417,   3586,   3936,
                4088,   4395,   4652,   4928,   5110,   5317,   5639,   5902,
                6132,   6531,   6845,   7100,   7154,   7401,   7701,   7926};

int A_1[] = {   99,      471,    641,    984,   1220,   1457,   1793,   2011,
                2259,   2464,   2837,   3036,   3114,   3462,   3770,   4022,
                4361,   4518,   4901,   5050,   5206,   5489,   5812,   6007,
                6376,   6599,   7007,   7113,   7205,   7536,   7857,   8079};       

inline unsigned char count_one(unsigned char in)
{
	static unsigned char out[16] = {0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4};

	int o = out[in & 0x0f];
	o += out[(in >> 4) & 0x0f];

	return o;
}

inline unsigned char count_one_u32(unsigned int in)
{
    
        int o  = count_one((in >> 0 ) & 0xFF);
	    o += count_one((in >> 8 ) & 0xFF);
	    o += count_one((in >> 16) & 0xFF);
	    o += count_one((in >> 24) & 0xFF);

	    return o;
}
           
unsigned char H_matrix[1022][8176];
unsigned int H_gather[1022][256];
unsigned int data_in[256];
unsigned short one_sum[1022];
unsigned short H_one_loc[1022][32];
unsigned short err_bit_sum[8176];
int err_bit_cnt = 0;
unsigned char data_bit[8176 + 2];

unsigned char B2b_map[256][8];

void B2b_gen()
{
    for (int i = 0; i < 256; i++)
    {
        for (int j = 0; j < 8; j++)
        {
            B2b_map[i][j] = (i & (1 << (7-j))) ? 1 : 0;
        }
        
    }
    
}

void u32cpy(void *dst_i, void *src_i)
{
    char *dst = (char *)dst_i;
    char *src = (char *)src_i;
    dst[3] = src[0];
    dst[2] = src[1];
    dst[1] = src[2];
    dst[0] = src[3];
}

void H_gen()
{
    memset(H_matrix, 0, sizeof(H_matrix));

    for (int j = 0; j < 32; j++)
    {
        H_matrix[0][A_0[j]] = 1;
    }
    

    for (int i = 0; i < 511 - 1; i++)
    {
        for (int j = 0; j < 8176; j++)
        {
            if (H_matrix[i][j])
            {
                H_matrix[i + 1][((j + 1) % 511) == 0 ? j + 1 - 511 : j + 1] = 1;
            }
            
        }
        
    }
    for (int j = 0; j < 32; j++)
    {
        H_matrix[511][A_1[j]] = 1;
    }
    

    for (int i = 511; i < 1022 - 1; i++)
    {
        for (int j = 0; j < 8176; j++)
        {
            if (H_matrix[i][j])
            {
                H_matrix[i + 1][((j + 1) % 511) == 0 ? j + 1 - 511 : j + 1] = 1;
            }
            
        }
        
    }
    
}

void H_gather_gen()
{
    memset(H_gather, 0, sizeof(H_gather));
    for (int i = 0; i < 1022; i++)
    {
        for (int j = 0; j < 8176; j++)
        {
            H_gather[i][j / 32] |= (unsigned int)(H_matrix[i][j]) << (32 - 1 - (j % 32));
            
        }
        
    }
    
}

void H_loc_gen()
{
    memset(H_one_loc, 0, sizeof(H_one_loc));
    for (int i = 0; i < 1022; i++)
    {
        int loc_cnt = 0;
        for (int j = 0; j < 8176; j++)
        {
            if (H_matrix[i][j])
            {
                if (loc_cnt == 32)
                {
                    printf("ccsds H matrix error, more than 32 in a row\n");
                    #ifdef _WIN32
                        exit(1);
                    #endif
                }
                H_one_loc[i][loc_cnt ++] = j;
                               
            }
            
        }
        if (loc_cnt != 32)
        {
            printf("ccsds H matrix error, less than 32 in a row\n");
            #ifdef _WIN32
                exit(1);
            #endif
        }
        
    }
}

void LDPC_check()
{

    memset(one_sum, 0, sizeof(one_sum));
    for (int i = 0; i < 1022; i++) {
        for (int j = 0; j < 32; j++) {
            one_sum[i] ^= data_bit[H_one_loc[i][j]];
        }
    }
}

int LDPC_corr()
{
    int max_loc = -1, max_val = -1;
    for (int i = 0; i < 1022; i++) {
        if (one_sum[i]) {
            for (int k = 0; k < 32; k++) {
                int idx = H_one_loc[i][k];
                int v = ++err_bit_sum[idx];
                if (v > max_val) {
                    max_val = v;
                    max_loc = idx;
                }
            }
        }
    }
    if (max_val <= 0) return 1;
    data_bit[max_loc] ^= 1;
    err_bit_cnt++;
    memset(err_bit_sum, 0, sizeof(err_bit_sum));
    return 0;
    
}

int LDPC_CheckCorr()
{
    int max_loc = -1, max_val = -1;
    memset(one_sum, 0, sizeof(one_sum));
    for (int i = 0; i < 1022; i++) {
        for (int j = 0; j < 32; j++) {
            one_sum[i] ^= data_bit[H_one_loc[i][j]];
        }
        if (one_sum[i]) {
            for (int k = 0; k < 32; k++) {
                int idx = H_one_loc[i][k];
                int v = ++err_bit_sum[idx];
                if (v > max_val) {
                    max_val = v;
                    max_loc = idx;
                }
            }
        }
    }

    if (max_val <= 0) return 1;
    data_bit[max_loc] ^= 1;
    err_bit_cnt++;
    memset(err_bit_sum, 0, sizeof(err_bit_sum));
    return 0;
}

void write_H_file()
{
    FILE* f1 = fopen("./H_GM.bin", "wb+");
    for (int i = 0; i < 1022; i++)
    {
        for (int j = 0; j < 256; j++)
        {
            unsigned char temp[4];
            u32cpy(temp, &H_gather[i][j]);
            fwrite(temp, 1, 4, f1);
            
        }
        
    }
    

}

int load_one_frame(FILE * fi)
{
    unsigned char read_head[4];
    int readed = 0;
    do
    {
        do
        {
            readed = fread(read_head, 1, 1, fi);
            if (readed != 1)
            {
                return 0;
            }
            
        } while (read_head[0] != 0x1A);

        readed = fread(read_head + 1, 1, 3, fi);
        if (readed != 3)
        {
            return 0;
        }
    } while (read_head[1] != 0xCF || read_head[2] != 0xFC || read_head[3] != 0x1D);

    u32cpy(data_in, read_head);

    unsigned char temp_data[1024];

    readed = fread(temp_data, 1, 1020, fi);
    if (readed != 1020)
    {
        return 0;
    }

    memset(data_bit, 0, 18);
    int pos = 18;
    for (int j = 0; j < 1020; j++) {
        memcpy(&data_bit[pos], B2b_map[temp_data[j]], 8);
        pos += 8;
    }
    
    return 1;
    
}

int main()
{
    H_gen();
    H_gather_gen();
    H_loc_gen();
    B2b_gen();
    // write_H_file();

    FILE* f2 = fopen("LDPCdt.bin", "rb");
    // FILE* f3 = fopen("LDPCcomp.bin", "wb+");

    LARGE_INTEGER freq, start, end;
    QueryPerformanceFrequency(&freq); // 获取计数器频率
    QueryPerformanceCounter(&start);
    for (int i = 0; i < 1000; i++)
    {
        if(!load_one_frame(f2))
            return 1;
        
        int r1;

        for (int j = 0; j < 30; j++)
        {
            // LDPC_check();
            // r1 = LDPC_corr();

            r1 = LDPC_CheckCorr();
            if (r1)
            {
                // printf("correct out at %d it\n",j);
                break;
                
            }
            
        }
        
    }
    QueryPerformanceCounter(&end);
    double elapsed = (double)(end.QuadPart - start.QuadPart) / freq.QuadPart;
    printf("运行时间: %.9f 秒\n", elapsed);
    
    
    return 0;
}