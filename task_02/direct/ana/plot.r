library(ggplot2)
library(latex2exp)
theme_set(theme_bw(base_size=10))


data <- read.csv("task_02/direct/ana/analysis.csv", sep="")

c <- ggplot(data) +
    geom_line(aes(x=t*14.9196*1000, y=tot*(6.70250e-2)^2/1e9)) +
    xlab("Time [Tyr]") + 
    ylab(TeX(r"(Energy [$M_{sol}\,pa^2\,Tyr^{-2}$])")) +
    ggtitle("Total Energy over time")
c
ggsave("task_02/direct/ana/total.pdf", c, width=100, height=60,units = "mm")


c <- ggplot(data) +
    geom_line(aes(x=t*14.9196*1000, y=kin*(6.70250e-2)^2/1e9, color="Kinetic")) +
    geom_line(aes(x=t*14.9196*1000, y=pot*(6.70250e-2)^2/1e9, color="Potential")) +
    xlab("Time [Tyrs]") +
    ylab(TeX(r"(Energy [$M_{sol}\,pa^2\,Tyr^{-2}$])")) +
    labs(color="Component") +
    ggtitle("Cluster Energies")

ggsave("task_02/direct/ana/split.pdf", c, width=100, height=60,units = "mm")
