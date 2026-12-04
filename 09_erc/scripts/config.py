ERC='/path/to/home/PfragilePinui/ERC'
OF={'sea':f'{ERC}/OF_sea/Results_Dec01','all':f'{ERC}/OF_all/Results_Dec01_1'}   # enraizados en Pgonderi / PrelictumSGS1like
MINR={'sea':10,'all':16}
def jobs():
    """{job: (clade, focal, lista)} desde jobs.tsv (excluye allSpecies, que no tiene lista)"""
    out={}
    for l in open(f'{ERC}/jobs.tsv'):
        c,j,sp,lst,*_=l.rstrip('\n').split('\t')
        if lst!='-': out[j]=(c,sp,lst)
    return out
