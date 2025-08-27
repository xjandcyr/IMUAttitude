class Madgwick
{
public:
    Madgwick();
    ~Madgwick();
    void madgwickUpdate(float gx, float gy, float gz, float ax, float ay, float az,
                        float& qDot_w, float& qDot_x, float& qDot_y, float& qDot_z);
    void computeAngles(float gyroX, float gyroY, float gyroZ, 
                       float& roll, float& pitch, float& yaw, 
                       float& q0, float& q1, float& q2, float& q3, 
                       float& R11, float& R21, float& R31, float& R32, float& R33);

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
