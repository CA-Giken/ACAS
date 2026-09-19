# ACAS / Adaptive Casting Assistance System  
ACAS is a collective term for the functions of the reel OS (reel control software) designed to dramatically improve the operability of baitcasting reels.

----

## ACAS Requirements
- Level-I / Auto Braking  
The reel must autonomously determine the optimal braking force based on wind conditions and lure type.
The system must minimize backlash while simultaneously maximizing casting distance.
- Level-II / Auto Braking+
In addition to Level-I requirements, the reel must be capable of automatically identifying the line type (nylon, fluorocarbon, or PE).
- Level-III / Auto Thumbing
In addition to Level-II requirements, the reel must be capable of automatically stopping the spool when the lure hits the water.

## Methology
1. Based on Control Engineering
    - PID Control, Modern Control or Motion Control
2. Based on AI
    - Physical AI

---
![Caster Burner](casterburner.png)
**Caster Burner** is our implementation of ACAS. It enhances and accelerates your casting experience like never before.

## Principle
Based on modern control principles, **Caster Burner** provides real-time feedback on line tension, maintaining the tension at the lowest possible level.
As a result, **Caster Burner** reduces backlash while simultaneously extending casting distance.

## Our goals
Adding to the requirements for ACAS, Caster Burner aims to achieve these goals.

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
