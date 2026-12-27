# Reporting problems

Please report problems with Josaic [as an issue of this project](https://github.com/ZoomingGuy2/Josaic/issues), and not to the original JoSIM.

**Before you write,** these three things often explain a strange result:

- Is there a [warning](messages.md), or [a mistake that gives no message](messages.md#mistakes-without-a-message)?
- Does the result change with [half the timestep](guide_timestep.md)?
- Does `josaic -r` give the same result? It follows JoSIM's own method. If the two differ by more than rounding errors, we would like to know.

**A good report** contains

- the smallest netlist that shows the problem, as a file;
- the command that you ran, and what you expected instead of what you got;
- the output of `josaic -V 1` with this netlist. It shows the version, the engine, the timestep and the seed.

The [changelog](https://github.com/ZoomingGuy2/Josaic/blob/master/CHANGELOG.md) lists what was fixed in each version, and the newest one is on the page of the
[releases](https://github.com/ZoomingGuy2/Josaic/releases). Questions and wishes are welcome as issues too.
