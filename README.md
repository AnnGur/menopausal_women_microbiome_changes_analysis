# Microbiome Data Analysis Workflow

```mermaid
graph TD
    A[Raw Data Input] --> B[Initial Data Processing]
    B --> C[Diversity Analysis]
    B --> D[Network Analysis]
    B --> E[PCA Analysis]
    B --> F[Differential Abundance Analysis]

    subgraph "1. Initial Data Processing"
        B1[Load metadata] --> B2[Filter samples]
        B2 --> B3[Extract relative abundance data]
        B3 --> B4[Aggregate to genus level]
        B4 --> B5[Filter low prevalence taxa]
    end

    subgraph "2. Diversity Analysis"
        C1[Calculate Alpha Diversity] --> C2[Shannon Index]
        C1 --> C3[Simpson Index]
        C4[Calculate Beta Diversity] --> C5[Bray-Curtis Distance]
        C2 --> C6[Statistical Testing]
        C3 --> C6
        C5 --> C6
    end

    subgraph "3. Network Analysis"
        D1[Calculate correlations] --> D2[Create network]
        D2 --> D3[Identify key taxa]
        D3 --> D4[Pathway analysis]
    end

    subgraph "4. PCA Analysis"
        E1[Perform PCA] --> E2[Calculate variance explained]
        E2 --> E3[Extract loadings]
        E3 --> E4[Identify key contributors]
    end

    subgraph "5. Differential Abundance Analysis"
        F1[Calculate fold changes] --> F2[Statistical testing]
        F2 --> F3[Volcano plot]
        F3 --> F4[Identify significant taxa]
    end

    subgraph "Focus on Anaerobutyricum"
        G1[Extract Anaerobutyricum data]
        G2[Correlation analysis]
        G3[Abundance comparison]
        G4[Network position]
    end

    B --> G1
    D --> G2
    F --> G3
    D --> G4
```
