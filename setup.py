from setuptools import setup, find_packages

description = 'Automated Dose Prediction (ADP)'
long_description = 'Performs preclinical human dose projection with the best PK analysis method selected by raw data objectively, based on pharmacokinetic (PK) data and compound properties'

classifiers = [
    'Development Status :: 4 - Beta',
    'Intended Audience :: Science/Research',
    'Topic :: Scientific/Engineering :: Bio-Informatics',
    'Topic :: Scientific/Engineering :: Medical Science Apps.',
    'Operating System :: Microsoft :: Windows',
    'Operating System :: POSIX :: Linux',
    'Operating System :: MacOS',
    'License :: OSI Approved :: MIT License',
    'Programming Language :: Python :: 3'
]

setup(
    name='adp',
    packages=find_packages(),
    version="1.0.0",
    description=description,
    long_description=long_description,
    author='MSD',
    license='MIT',
    classifiers=classifiers,
    python_requires='>=3.8',
    install_requires=[
        'numpy>=1.20.0',
        'scipy>=1.7.0',
        'pandas>=1.3.0'
    ],
    entry_points={
        'console_scripts': [
            'adp=adp.run:main',
        ],
    },
)
