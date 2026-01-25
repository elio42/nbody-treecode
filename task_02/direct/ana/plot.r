library(ggplot2)
theme_set(theme_bw(base_size=10))


data <- read.csv("task_02/direct/ana/analysis.csv", sep="")

c <- ggplot(data) +
    geom_line(aes(x=t, y=tot)) +
    xlab("Time [years]") + 
    ylab("Total Energy") +
    ggtitle("Cluster Total Energy")
c
ggsave("task_02/direct/ana/total.pdf", c, width=100, height=60,units = "mm")


c <- ggplot(data) +
    geom_line(aes(x=t, y=kin, color="Kinetic")) +
    geom_line(aes(x=t, y=pot, color="Potential")) +
    xlab("Time [years]") +
    ylab("Energy") +
    labs(color="Energy") +
    ggtitle("Cluster Energies")

ggsave("task_02/direct/ana/split.pdf", c, width=100, height=60,units = "mm")
