# ACE / Autonomy Casting Engine  
ACE(Autonomy Casting Engine) is a braking system for the [Baitcasting Reel](https://en.wikipedia.org/wiki/Fishing_reel#Baitcasting_reel). It automatically applies the appropriate brakes under any wind conditions or when using various lures, helping to prevent backlash and simultaneously extend casting distance.

----
## Key Performance Requirements
1. Automonous braking
    - No human adjustment needed

2. Backlash-free
    - Regardless of any wind condition or the type of lures

3. Maximum distance
    - Do not apply too much brake; use the minimum amount necessary to prevent backlash.

## Methology
1. Based on Control Engineering
    - PID Control, Modern Control or Motion Control
2. Based on AI
    - Physical AI

---
![Caster Burner](casterburner.png)
**Caster Burner** is our implementation of ACE. It enhances and accelerates your casting experience like never before.

## Principle
Based on modern control principles, **Caster Burner** provides real-time feedback on line tension, maintaining the tension at the lowest possible level.
As a result, **Caster Burner** reduces backlash while simultaneously extending casting distance.

## Our goals
Adding to the key requirements for ACE, Caster Burner aims to achieve these goals.

1. Minimal hardware
    - No sensor needed

2. Monitoring and Configuration
    - Providing applications for smartphones

3. Open Source
    - Compatible with the [Arduino](https://www.arduino.cc/)

## 技術開示

- [制御技術について](disclosure/README.md)
- [実装技術について](Implement.md)
- [ソースコード](Arduino/dcuino3)
