class Madgwick
{
public:
    Madgwick();
    ~Madgwick();
    void madgwickUpdate(float gx, float gy, float gz, float ax, float ay, float az);
    void computeAngles(float& roll, float& pitch, float& yaw);
    float invSqrt(float x);
private:
    struct Tmadgwick
    {
        float beta;
        float sample_freq;
        float q0;
        float q1;
        float q2;
        float q3; 
    };
    
    Tmadgwick *_handle;
};
